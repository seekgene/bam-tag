/* add_bc — extract cell barcode / UMI from BAM read names into 10x-style tags.
 *
 * Input QNAME format:
 *   <CB>_<UMI>_<corr>:<instrument-run>:<lane>:<flowcell>:<tile>:<x>:<y>
 * Writes CB/CR/UB/UR aux tags and, by default, trims the
 * "<CB>_<UMI>_<corr>:" prefix off the read name. See README.md and
 * docs/DEVELOPMENT.md for the full design.
 */
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <time.h>

/* trim_qname maintains the 4-byte QNAME alignment padding tracked by
   bam1_core_t.l_extranul, present since htslib 1.10 (developed on 1.24). */
#if !defined(HTS_VERSION) || HTS_VERSION < 101000
#error "add_bc requires htslib >= 1.10 (bam1_core_t.l_extranul)"
#endif

#define ADD_BC_VERSION "1.0.0"

#define BC_MAX   256  /* barcode / UMI buffer; covers the 254-char QNAME limit, no fixed length assumed */
#define CORR_MAX 256  /* correction-token buffer */

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static long arg_long(const char *opt, const char *val) {
    char *end;
    errno = 0;
    long v = strtol(val, &end, 10);
    if (errno != 0 || end == val || *end != '\0') {
        fprintf(stderr, "error: invalid integer for %s: %s\n", opt, val);
        exit(1);
    }
    return v;
}

/* True when both paths refer to the same file; used to refuse writing the
   output over the input. */
static int same_file(const char *a, const char *b) {
    char ra[PATH_MAX], rb[PATH_MAX];
    if (strcmp(a, b) == 0) return 1;
    if (!realpath(a, ra)) return 0;
    if (!realpath(b, rb)) return 0;
    return strcmp(ra, rb) == 0;
}

/* Parse QNAME: <cb>_<umi>_<corr>:<...>
   Returns 0 on success, -1 on malformed input (or a buffer that would
   overflow). corr is the token up to the first ':' of the third segment;
   defaults to "M" when there is no third segment. */
static int parse_qname(const char *q,
                       char *cb,   size_t cb_cap,
                       char *umi,  size_t umi_cap,
                       char *corr, size_t corr_cap) {
    const char *p1 = strchr(q, '_');
    if (!p1) return -1;
    const char *p2 = strchr(p1 + 1, '_');

    size_t lcb  = (size_t)(p1 - q);
    size_t lumi = p2 ? (size_t)(p2 - p1 - 1) : strlen(p1 + 1);
    if (lcb == 0 || lumi == 0) return -1;          /* empty segment: malformed */
    if (lcb >= cb_cap || lumi >= umi_cap) return -1;

    memcpy(cb,  q,      lcb);  cb[lcb]   = '\0';
    memcpy(umi, p1 + 1, lumi); umi[lumi] = '\0';

    strcpy(corr, "M");
    if (p2) {
        const char *rest  = p2 + 1;
        const char *colon = strchr(rest, ':');
        size_t lc = colon ? (size_t)(colon - rest) : strlen(rest);
        if (lc >= corr_cap) return -1;
        memcpy(corr, rest, lc); corr[lc] = '\0';
    }
    return 0;
}

/* Rebuild the raw barcode (CR) from the corrected barcode (cb) and the
   correction token (corr): "M" (no correction) or a concatenation of
   <0-based position><base> pairs, e.g. "16A", "16A3G".
   Returns 0 on success, -1 on malformed input. */
static int rebuild_cr(const char *cb, const char *corr, char *cr, size_t cap) {
    size_t n = strlen(cb);
    if (n + 1 > cap) return -1;
    memcpy(cr, cb, n + 1);

    if (strcmp(corr, "M") == 0) return 0;

    const char *p = corr;
    while (*p) {
        if (*p < '0' || *p > '9') return -1;       /* expect a position first */
        long pos = 0;
        while (*p >= '0' && *p <= '9') { pos = pos * 10 + (*p - '0'); p++; }
        char base = *p;                            /* base at that position in the raw barcode */
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T' && base != 'N')
            return -1;
        p++;
        if (pos >= (long)n) continue;              /* variable-length barcode: ignore out-of-range positions */
        cr[pos] = base;
    }
    return 0;
}

/* Trim the QNAME in place to new_qname (which may point into b->data as a
   suffix of the old QNAME — it is copied first, so this is safe).
   Trimming memmoves the CIGAR/SEQ/QUAL/tags forward and updates l_qname and
   l_data — and l_extranul, see below. */
static void trim_qname(bam1_t *b, const char *new_qname) {
    size_t new_len = strlen(new_qname);              /* new QNAME char count (no NUL) */
    size_t old_lq  = b->core.l_qname;                /* old length (incl. 4-byte alignment padding) */
    size_t base    = new_len + 1;                    /* plus one terminating NUL */
    if (base >= old_lq) return;                      /* nothing to trim */

    /* The QNAME is padded with NULs up to a 4-byte boundary so the CIGAR
       stays 32-bit aligned. core.l_qname *includes* that padding, and
       core.l_extranul (0-3) records how many of those NULs are extra; when
       writing, htslib emits l_qname - l_extranul. Both fields must be set. */
    size_t extranul = (4 - (base & 3)) & 3;
    size_t new_lq   = base + extranul;
    char tmp[BC_MAX];
    if (new_lq > sizeof(tmp)) return;

    memcpy(tmp, new_qname, base);                    /* qname + terminating NUL */
    memset(tmp + base, 0, extranul);                 /* alignment padding NULs */

    memmove(b->data + new_lq, b->data + old_lq, b->l_data - old_lq);
    memcpy(b->data, tmp, new_lq);
    b->l_data          -= (old_lq - new_lq);
    b->core.l_qname     = (uint16_t)new_lq;
    b->core.l_extranul  = (uint8_t)extranul;
}

static void usage(FILE *f, const char *argv0) {
    fprintf(f,
        "usage: %s [options] in.bam|in.cram\n"
        "\n"
        "Parse cell barcode / UMI from read names into 10x-style tags\n"
        "(CB/CR/UB/UR) and trim the read name.\n"
        "\n"
        "  -o FILE     output BAM (required)\n"
        "  -t N        compression threads (default 16)\n"
        "  -n N        process only the first N records (0 = all)\n"
        "  -r N        report throughput every N records\n"
        "  -k          keep the full QNAME (default: trim the barcode/UMI prefix)\n"
        "  -T ref.fa   reference FASTA (with .fai) for CRAM input\n"
        "  -V          print version\n",
        argv0);
}

int main(int argc, char **argv) {
    const char *out_path = NULL;
    const char *ref_path = NULL;  /* CRAM reference FASTA (with .fai); not needed for BAM */
    int n_threads = 16;
    long max_records = 0;         /* 0 = all */
    long report_every = 1000000;
    int keep_qname = 0;
    int opt;

    static struct option longopts[] = {
        {"out",          required_argument, 0, 'o'},
        {"threads",      required_argument, 0, 't'},
        {"max-records",  required_argument, 0, 'n'},
        {"report-every", required_argument, 0, 'r'},
        {"keep-qname",   no_argument,       0, 'k'},
        {"reference",    required_argument, 0, 'T'},
        {"version",      no_argument,       0, 'V'},
        {0, 0, 0, 0}
    };

    while ((opt = getopt_long(argc, argv, "o:t:n:r:kT:V", longopts, NULL)) != -1) {
        switch (opt) {
            case 'o': out_path = optarg; break;
            case 't': n_threads = (int)arg_long("-t", optarg); break;
            case 'n': max_records = arg_long("-n", optarg); break;
            case 'r': report_every = arg_long("-r", optarg); break;
            case 'k': keep_qname = 1; break;
            case 'T': ref_path = optarg; break;
            case 'V':
                printf("add_bc %s (htslib %s)\n", ADD_BC_VERSION, hts_version());
                return 0;
            default:
                usage(stderr, argv[0]);
                return 1;
        }
    }
    if (optind >= argc) { fprintf(stderr, "error: missing input file\n"); usage(stderr, argv[0]); return 1; }
    const char *in_path = argv[optind];
    if (!out_path)      { fprintf(stderr, "error: missing -o FILE\n");      usage(stderr, argv[0]); return 1; }
    if (n_threads < 1)  { fprintf(stderr, "error: -t must be >= 1\n"); return 1; }

    if (same_file(in_path, out_path)) {
        fprintf(stderr, "error: output must differ from the input file (%s)\n", in_path);
        return 1;
    }

    samFile *in = sam_open(in_path, "r");
    if (!in)  { perror("sam_open in");  return 1; }
    if (ref_path && hts_set_fai_filename(in, ref_path) != 0) {
        fprintf(stderr, "failed to set reference %s\n", ref_path);
        return 1;
    }
    samFile *out = sam_open(out_path, "wb");
    if (!out) { perror("sam_open out"); return 1; }

    if (n_threads > 1) {
        hts_set_threads(in,  n_threads > 4 ? 4 : n_threads); /* BAM read side is single-threaded; harmless */
        hts_set_threads(out, n_threads);                     /* write side: multi-threaded BGZF compression */
    }

    bam_hdr_t *h = sam_hdr_read(in);
    if (!h) { fprintf(stderr, "failed to read header\n"); return 1; }
    if (sam_hdr_write(out, h) < 0) { fprintf(stderr, "failed to write header\n"); return 1; }

    bam1_t *b = bam_init1();
    long n = 0, skipped = 0;
    double t0 = now_s(), t_last = t0;
    long last_n = 0;
    int ret;

    while ((ret = sam_read1(in, h, b)) >= 0) {
        char cb[BC_MAX], umi[BC_MAX], corr[CORR_MAX], cr[BC_MAX];
        if (parse_qname(bam_get_qname(b), cb, sizeof(cb),
                        umi, sizeof(umi), corr, sizeof(corr)) == 0) {
            /* CB/UB/UR can always be written; CR only if the correction
               token parses and rebuilds successfully */
            bam_aux_update_str(b, "CB", (int)strlen(cb),  cb);
            bam_aux_update_str(b, "UB", (int)strlen(umi), umi);
            bam_aux_update_str(b, "UR", (int)strlen(umi), umi); /* UMI is never corrected: UR == UB */
            if (rebuild_cr(cb, corr, cr, sizeof(cr)) == 0)
                bam_aux_update_str(b, "CR", (int)strlen(cr), cr);

            /* The information now lives in tags: drop the
               <barcode>_<umi>_<corr>: prefix, keep the flowcell/coordinates
               part (which keeps molecules unique).
               Note: update_str may realloc b->data, so re-fetch the qname
               pointer instead of reusing one from before. */
            if (!keep_qname) {
                char *q = bam_get_qname(b);
                const char *u1 = strchr(q, '_');
                const char *u2 = u1 ? strchr(u1 + 1, '_') : NULL;
                if (u2) {
                    const char *colon = strchr(u2 + 1, ':');
                    if (colon) trim_qname(b, colon + 1);
                }
            }
        } else {
            skipped++;
        }

        if (sam_write1(out, h, b) < 0) { fprintf(stderr, "write failed\n"); return 1; }

        n++;
        if (max_records > 0 && n >= max_records) break;

        if (report_every > 0 && n % report_every == 0) {
            double t = now_s();
            double rate = (n - last_n) / (t - t_last);
            fprintf(stderr, "\r%ld records, %.0f rec/s", n, rate);
            t_last = t; last_n = n;
        }
    }
    if (ret < -1) { fprintf(stderr, "read error\n"); return 1; }

    double t1 = now_s();
    fprintf(stderr, "\nDone: %ld records in %.2fs, %.0f rec/s total, %ld skipped (bad qname)\n",
            n, t1 - t0, (t1 - t0) > 0 ? n / (t1 - t0) : 0, skipped);

    bam_destroy1(b);
    bam_hdr_destroy(h);
    sam_close(in);
    sam_close(out);
    return 0;
}
