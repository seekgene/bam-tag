# add_bc — design & development notes

> Tool: `add_bc` | Language: C + htslib | Purpose: parse the cell barcode / UMI
> encoded in BAM read names, write them as standard tags, and shorten the read
> name.

---

## 0. Repository layout

```
add_bc.c                  the whole tool (single file)
Makefile                  make / make static / make test / make clean
scripts/build_static.sh   self-contained static build (downloads and builds
                          libdeflate, xz, htslib from source)
tests/run_tests.sh        functional tests (synthetic BAM/CRAM fixtures,
                          asserted with samtools)
.github/workflows/ci.yml  CI: dynamic + static build, tests on every push
```

---

## 1. Background

The input is a single-cell paired-end BAM whose read names encode the cell
barcode, the UMI, and barcode error-correction information. Requirements:

1. Parse the barcode / UMI carried in the read name **into standard aux tags**;
2. Fast and memory-light (the reference file was ~47.6 GB / 1.05 billion
   records);
3. Following 10x BAM conventions, record **both the raw and the corrected
   barcode**;
4. Once the information lives in tags, **shorten the read name** (drop the
   now-redundant prefix).

---

## 2. Read-name structure

```
<CB>_<UB>_<corr>:<instrument-run>:<lane>:<flowcell>:<tile>:<x>:<y>
```

| Segment | Meaning | Notes |
|---|---|---|
| `<CB>` | corrected cell barcode | typical 17 bp, **variable length** |
| `<UB>` | UMI | typical 12 bp, **variable length, never corrected** |
| `<corr>` | correction marker | `M` or concatenated `<position><base>` pairs (see below) |
| `:<...>` | instrument / flowcell / tile / coordinates | **unique molecule ID, kept** |

### Correction marker `<corr>` semantics

- `M` → barcode **not corrected**, raw barcode == corrected barcode;
- `16A` → the **raw** barcode had `A` at position **16 (0-based)** (the
  correction replaced it with the base now seen in `CB`);
- multiple corrections → position+base pairs concatenated, e.g. `16A3G`.

Examples (read names):

```
GCAGGCTCGACAACGTT_CGACGTATGTCA_M:RUN001:1:1101:1000:2000
CATTGCCATGATAACGT_CGACTACATTGA_16A:RUN001:2:1101:1000:2001
```

---

## 3. Approach

| Approach | Throughput | Memory | Complexity |
|---|---|---|---|
| pysam (Python) | ~hundreds of k rec/s | low | low |
| **C + htslib (chosen)** | **~2M rec/s** | **2–6 MB** | medium |

Conclusion: this is a pure streaming job (read a record, edit tags, write a
record), so memory is naturally constant. **C + htslib** delivers the
throughput and avoids Python's per-record interpreter overhead.

### 3.1 Build environment and library requirements

**Toolchain**: any C99-capable gcc or clang.

**htslib**: ≥ **1.10** required — `trim_qname` maintains the
`bam1_core_t.l_extranul` alignment field, enforced with a compile-time
`#error`. Developed and tested against **1.24**.

> Beware ancient system `libhts` builds: e.g. an htslib 1.9 whose
> `libhts.so` links against the long-EOL OpenSSL 1.0 (`libcrypto.so.10`)
> cannot be linked at all. Use htslib ≥ 1.10, or let
> `scripts/build_static.sh` build a fresh one from source.

**Runtime dependencies of the dynamic build** (resolved via `-rpath` into the
htslib prefix):

| Library | Role |
|---|---|
| libhts | BAM/CRAM I/O |
| libdeflate | fast DEFLATE |
| liblzma | CRAM / LZMA |
| libbz2 | BZ2 |
| libz | zlib |
| glibc / libm / libpthread / libdl | system runtime |

**Dynamic build**:

```bash
make HTSLIB_PREFIX=/path/to/prefix-with-htslib
# raw equivalent:
gcc -O3 -Wall -Wextra -o add_bc add_bc.c \
  -I$PREFIX/include -L$PREFIX/lib -lhts -lpthread -lz -lm \
  -Wl,-rpath,$PREFIX/lib
```

**Static build** (`scripts/build_static.sh`): full static linking needs `.a`
archives for every dependency. htslib's `libhts.a` wants
`libdeflate`/`liblzma`/`libz`/`libbz2`, and `libdeflate.a` / `liblzma.a` are
rarely installed. Solution — build them all from source:

1. **libdeflate.a**: `git clone https://github.com/ebiggers/libdeflate.git` + cmake;
2. **liblzma.a**: xz sources with `./configure --disable-shared` + `make install`
   (needed for CRAM's lzma codec);
3. **libbz2**: left out (`--disable-bz2`; CRAM 3.x essentially never uses bz2 —
   add a `libbz2.a` if you ever need it);
4. htslib rebuilt with `--disable-bz2 --with-libdeflate`, then `add_bc.c`
   linked with `-static`.

Result: `add_bc_static` ≈ 5.4 MB, `statically linked`, output identical to
the dynamic build, supports BAM and CRAM input. One command reproduces it:
`./scripts/build_static.sh`.

---

## 4. Core design

### 4.1 Data flow

```
sam_read1 reads one record
   │
   ├─ parse_qname  extract cb / umi / corr (into stack buffers)
   ├─ rebuild_cr   reconstruct the raw barcode cr from cb + corr
   ├─ bam_aux_update_str  write the CB / UB / UR / CR tags
   ├─ trim_qname   shorten the QNAME (drop the <CB>_<UB>_<corr>: prefix)
   └─ sam_write1   write one record
```

### 4.2 10x-style tag mapping

| Tag | Type | Meaning | Source |
|---|---|---|---|
| `CB:Z:` | string | corrected cell barcode | first QNAME segment |
| `CR:Z:` | string | raw cell barcode | **reconstructed** from first segment + correction marker |
| `UB:Z:` | string | UMI | second QNAME segment (never corrected) |
| `UR:Z:` | string | raw UMI | second segment (UR == UB) |

### 4.3 CR reconstruction algorithm

```
CR = CB
if corr == "M": return CR
else: parse <position, base> pairs; CR[position] = base
```

```c
static int rebuild_cr(const char *cb, const char *corr, char *cr, size_t cap) {
    size_t n = strlen(cb);
    memcpy(cr, cb, n + 1);
    if (strcmp(corr, "M") == 0) return 0;
    const char *p = corr;
    while (*p) {
        long pos = 0;
        while (*p >= '0' && *p <= '9') { pos = pos * 10 + (*p - '0'); p++; }
        char base = *p++;                       // A/C/G/T/N
        if (pos >= (long)n) continue;           // variable-length barcode: ignore out-of-range
        cr[pos] = base;
    }
    return 0;
}
```

### 4.4 QNAME trimming

Drop the `<CB>_<UB>_<corr>:` prefix, keep
`<instrument-run>:...:<tile>:<x>:<y>`.

> **Why keep any QNAME at all?** Paired-end read1/read2 pair up through an
> identical QNAME. Dropping the unique suffix would give many reads in the
> same cell the same name and break `samtools markdup` / `sort -n` and other
> downstream steps.

---

## 5. Key technical pitfalls (learned the hard way)

### 5.1 Use `bam_aux_update_str`, not `bam_aux_append`

- `bam_aux_append` does **no duplicate check**: if the record already has a
  tag with the same name you end up with two tags, and `bam_aux_get` returns
  only the first (stale) one — the new value is unreadable.
- `bam_aux_update_str` overwrites an existing tag, appends a missing one, and
  preserves tag order.

### 5.2 `realloc` invalidates pointers

`bam_aux_update_str` may `realloc` `b->data` when appending, which
invalidates any `bam_get_qname()` pointer taken beforehand.

**Countermeasures**:

- Parse into stack buffers first (`cb[256] / umi[256] / corr[256] / cr[256]`),
  then write the tags;
- **Re-call** `bam_get_qname(b)` right before trimming the QNAME.

### 5.3 The big one: the `l_extranul` field (trailing QNAME characters lost)

htslib tracks the QNAME's 4-byte alignment padding in
`bam1_core_t.l_extranul` (uint8_t, 0–3) — present since htslib 1.10 (this
project was developed against 1.24):

- **In-memory layout**: so that CIGAR data stays 32-bit aligned, the QNAME is
  padded with NULs up to a 4-byte boundary;
  - `core.l_qname` **includes** that padding;
  - `core.l_extranul` counts the **extra** NULs beyond the first (0–3).
- **On disk**: `bam_write1` writes `l_qname - l_extranul` (i.e. only one
  terminating NUL).

**Alignment rules** (two steps):

1. add one mandatory `\0` (terminator);
2. pad with `\0` until the total length is a multiple of 4.

**The original bug**: the first `trim_qname` updated `l_qname` and `l_data`
but **forgot `l_extranul`**. On write, the *old* padding count was subtracted,
truncating the tail of one test read's QNAME (`9991` → `99`). The fix:

```c
size_t base     = new_len + 1;              // rule 1: one mandatory \0
size_t extranul = (4 - (base & 3)) & 3;     // rule 2: pad to a multiple of 4
size_t new_lq   = base + extranul;

memcpy(tmp, new_qname, base);               // qname + mandatory \0
memset(tmp + base, 0, extranul);            // padding \0

memmove(b->data + new_lq, b->data + old_lq, b->l_data - old_lq);
memcpy(b->data, tmp, new_lq);
b->l_data          -= (old_lq - new_lq);
b->core.l_qname     = (uint16_t)new_lq;      // total length incl. padding
b->core.l_extranul  = (uint8_t)extranul;      // extra NUL count
```

---

## 6. Performance: threading

The bottleneck is not "parse + edit tags" (microseconds) but **BGZF
compression/decompression**. So threads only parallelize compression; the
parsing logic stays single-threaded:

```c
hts_set_threads(in,  min(n_threads, 4));  // read side: BAM decompress is effectively single-threaded; harmless
hts_set_threads(out, n_threads);          // write side: multi-threaded BGZF compression (biggest win)
```

**Why there is a sweet spot**: compression parallelism is bounded; the serial
chain (single-threaded read-side decompression + main-thread record handling)
dominates (Amdahl). Past the sweet spot, extra threads only add lock
contention, scheduling overhead and cache/memory-bandwidth pressure — and
throughput *drops*.

---

## 7. Performance results

Data: 47.6 GB / 1.05 billion records, on a busy 256-core shared machine.

### Throughput (5M records, written to a real file)

| Threads | Throughput |
|---|---|
| `-t 1` | 354k rec/s |
| `-t 8` | 1.66M rec/s |
| **`-t 16`** | **1.99M rec/s** (sweet spot) |
| `-t 32` | 1.83M rec/s (drops) |

### Peak memory

| Threads | Memory |
|---|---|
| `-t 1` | 2 MB |
| `-t 16` | 6 MB |

Memory is constant (streaming + one reused record + one compression buffer
per thread), independent of file size.

**Whole-file estimate**: `1.05B / 1.99M/s ≈ 530 s ≈ 9 min`; a retest on an
idle machine measured ~5M rec/s (≈ 4 min). The static and dynamic builds
perform identically.

---

## 8. Correctness verification

The automated suite (`tests/run_tests.sh`, run by CI on every push) covers,
on synthetic BAM and CRAM fixtures:

- tag writing and QNAME trimming (`M`, `16A`, `16A3G`);
- CR reconstruction: variable-length barcodes (10 bp / 30 bp), out-of-range
  positions (`20A` on a 10 bp barcode);
- pass-through of malformed QNAMEs (no underscore; no third segment keeps the
  full QNAME and defaults the marker to `M`);
- empty barcode/UMI segments treated as malformed;
- `-k` mode, `in == out` rejection, `--version`;
- CRAM input end-to-end (tags, trimmed QNAME, SEQ preserved);
- SEQ/QUAL/CIGAR byte-preservation of parsed records.

Earlier manual verification on real data:

| Check | Method | Result |
|---|---|---|
| CR reconstruction | unit tests (`M` / `16A` / `0G16A` / variable length 10/30 bp / out-of-range `20A`) | all passed |
| End-to-end | two real reads (`M` and `16A`), inspect CB/CR/UB/UR | correct |
| QNAME trimming | trimmed QNAME == original minus prefix, `cat -A` shows no lost characters | correct |
| Large sample | 5M records | **0 skipped**, all formats matched |

### Postscript: "duplicates" after trimming

608 records (0.03%) had a trimmed QNAME occurring more than twice; flag
analysis showed all of them are **supplementary alignments** (`0x800`,
additional parts of chimeric/split reads — same molecule, read1 + read2 +
supplementary). **Zero optical duplicates.** This is normal paired-end
behaviour and does not affect pairing or deduplication.

---

## 9. Usage

```bash
./add_bc_static -o /path/out.tagged.bam -t 16 /path/in.bam
# CRAM input needs a reference (or set REF_PATH):
./add_bc_static -T /path/genome.fa -o out.tagged.bam -t 16 in.cram
```

| Option | Description |
|---|---|
| `-o FILE` | output BAM (required; must differ from input) |
| `-t N` | compression threads (default 16, recommended 16) |
| `-n N` | process only the first N records (0 = all; for testing) |
| `-r N` | print throughput every N records |
| `-k` | keep the full QNAME (default: trim) |
| `-T ref.fa` | reference FASTA (with `.fai`) for CRAM input |
| `-V` | print version (includes the linked htslib version) |

Input may be BAM or CRAM; output is always BAM. CRAM without an embedded
reference needs `-T` or `REF_PATH`.

---

## 10. Conclusions

- **C + htslib streaming**: one record in, one record out, constant 2–6 MB of
  memory;
- Correct 10x-style `CB`/`CR`/`UB`/`UR` output, `CR` reconstructed from the
  correction marker, variable-length barcodes supported;
- QNAME trimming keeps the flowcell-unique suffix, so paired-end pairing and
  deduplication keep working;
- The key pitfall was htslib's `l_extranul` field — when changing the QNAME
  length you must maintain `l_qname`, `l_extranul` **and** `l_data` together;
- Sweet spot `-t 16` ≈ 2M rec/s under load (§7), ~5M rec/s idle; static and
  dynamic builds are equivalent; a full 1.05B-record file takes ~4–9 minutes.
