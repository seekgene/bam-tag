#include <htslib/sam.h>
#include <htslib/hts.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <time.h>

#define BC_MAX   256  /* barcode / umi 缓冲,覆盖 QNAME 上限(254),不假设固定长度 */
#define CORR_MAX 256  /* 纠错 token 缓冲 */

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* 解析 QNAME:<cb>_<umi>_<corr>:<...>
   返回 0 成功,-1 失败(格式不符或缓冲不够)。
   corr 取第三段第一个 ':' 之前的 token,无第三段时默认 "M"。 */
static int parse_qname(const char *q,
                       char *cb,   size_t cb_cap,
                       char *umi,  size_t umi_cap,
                       char *corr, size_t corr_cap) {
    const char *p1 = strchr(q, '_');
    if (!p1) return -1;
    const char *p2 = strchr(p1 + 1, '_');

    size_t lcb  = (size_t)(p1 - q);
    size_t lumi = p2 ? (size_t)(p2 - p1 - 1) : strlen(p1 + 1);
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

/* 从纠错后 barcode(cb)与纠错 token(corr)重建原始 barcode(CR)。
   corr 为 "M"(无纠错)或 "位置+碱基" 的拼接(位置 0-based),如 "16A"、"16A3G"。
   返回 0 成功,-1 失败(格式/越界)。 */
static int rebuild_cr(const char *cb, const char *corr, char *cr, size_t cap) {
    size_t n = strlen(cb);
    if (n + 1 > cap) return -1;
    memcpy(cr, cb, n + 1);

    if (strcmp(corr, "M") == 0) return 0;

    const char *p = corr;
    while (*p) {
        if (*p < '0' || *p > '9') return -1;       /* 期望数字开头 */
        long pos = 0;
        while (*p >= '0' && *p <= '9') { pos = pos * 10 + (*p - '0'); p++; }
        char base = *p;                            /* 该位置的原始碱基 */
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T' && base != 'N')
            return -1;
        p++;
        if (pos < 0 || pos >= (long)n) continue;  /* 位置越界:barcode 变长时忽略该处替换 */
        cr[pos] = base;
    }
    return 0;
}

/* 把 QNAME 就地缩短为 new_qname(new_qname 是 b->data 内以 null 结尾的新内容)。
   缩短会 memmove 后续 CIGAR/SEQ/QUAL/tags 前移,并更新 l_qname / l_data。
   new_qname 可指向 b->data 内部(原 QNAME 的后缀),函数会先拷贝,安全。 */
static void trim_qname(bam1_t *b, const char *new_qname) {
    size_t new_len = strlen(new_qname);              /* 新 QNAME 字符数(不含 null) */
    size_t old_lq  = b->core.l_qname;                /* 旧长度(含 4 字节对齐 padding) */
    size_t base    = new_len + 1;                    /* 含一个终止 null */
    if (base >= old_lq) return;                      /* 没有缩短 */

    /* qname 后需 pad NUL 使 CIGAR 32-bit 对齐;l_extranul 记录多余 NUL 数(0-3)。
       写 BAM 时 htslib 写的是 l_qname - l_extranul,故两字段都要设对。 */
    size_t extranul = (4 - (base & 3)) & 3;
    size_t new_lq   = base + extranul;
    char tmp[256];
    if (new_lq > sizeof(tmp)) return;

    memcpy(tmp, new_qname, base);                    /* qname + null */
    memset(tmp + base, 0, extranul);                 /* padding null */

    memmove(b->data + new_lq, b->data + old_lq, b->l_data - old_lq);
    memcpy(b->data, tmp, new_lq);
    b->l_data          -= (old_lq - new_lq);
    b->core.l_qname     = (uint16_t)new_lq;
    b->core.l_extranul  = (uint8_t)extranul;
}

int main(int argc, char **argv) {
    const char *out_path = NULL;
    const char *ref_path = NULL;  /* CRAM 参考基因组 fasta(带 .fai),BAM 无需 */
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
        {0, 0, 0, 0}
    };

    while ((opt = getopt_long(argc, argv, "o:t:n:r:kT:", longopts, NULL)) != -1) {
        switch (opt) {
            case 'o': out_path = optarg; break;
            case 't': n_threads = atoi(optarg); break;
            case 'n': max_records = atol(optarg); break;
            case 'r': report_every = atol(optarg); break;
            case 'k': keep_qname = 1; break;
            case 'T': ref_path = optarg; break;
            default:
                fprintf(stderr, "usage: %s [options] in.bam|in.cram\n", argv[0]);
                fprintf(stderr, "  -o out.bam   output BAM (required)\n");
                fprintf(stderr, "  -t N         compression threads (default 16)\n");
                fprintf(stderr, "  -n N         process only first N records (0 = all)\n");
                fprintf(stderr, "  -r N         report every N records\n");
                fprintf(stderr, "  -k           keep full qname (default: trim barcode/umi prefix)\n");
                fprintf(stderr, "  -T ref.fa    reference fasta for CRAM input (with .fai)\n");
                return 1;
        }
    }
    if (optind >= argc) { fprintf(stderr, "missing input bam\n"); return 1; }
    const char *in_path = argv[optind];
    if (!out_path)      { fprintf(stderr, "missing -o out.bam\n"); return 1; }

    samFile *in = sam_open(in_path, "r");
    if (!in)  { perror("sam_open in");  return 1; }
    if (ref_path && hts_set_fai_filename(in, ref_path) != 0) {
        fprintf(stderr, "failed to set reference %s\n", ref_path);
        return 1;
    }
    samFile *out = sam_open(out_path, "wb");
    if (!out) { perror("sam_open out"); return 1; }

    if (n_threads > 1) {
        hts_set_threads(in,  n_threads > 4 ? 4 : n_threads); /* BAM 读端单线程,设了无害 */
        hts_set_threads(out, n_threads);                     /* 写端 BGZF 多线程压缩 */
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
            /* CB/UB/UR 总是可写;CR 依赖纠错 token 能否成功重建 */
            bam_aux_update_str(b, "CB", (int)strlen(cb),  cb);
            bam_aux_update_str(b, "UB", (int)strlen(umi), umi);
            bam_aux_update_str(b, "UR", (int)strlen(umi), umi); /* UMI 不纠错,UR == UB */
            if (rebuild_cr(cb, corr, cr, sizeof(cr)) == 0)
                bam_aux_update_str(b, "CR", (int)strlen(cr), cr);

            /* 信息已进 tag,去掉 QNAME 的 <barcode>_<umi>_<corr>: 前缀,
               保留 flowcell/坐标/索引部分(维持唯一性)。
               注意 update_str 可能 realloc,需重新取 qname 指针。 */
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
