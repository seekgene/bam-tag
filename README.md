# add_bc

Extract the cell barcode / UMI encoded in BAM read names and write them as
standard 10x-style aux tags (`CB` / `CR` / `UB` / `UR`), then shorten the read
name. Pure streaming C + htslib: constant memory, ~2M records/s with 16
compression threads.

## Why

Single-cell read names carry everything:

```
<CB>_<UMI>_<corr>:<instrument-run>:<lane>:<flowcell>:<tile>:<x>:<y>
```

Downstream tooling (counting, demultiplexing, QC) expects barcodes as aux
tags, not encoded in the QNAME. `add_bc` converts an entire BAM in one
streaming pass and shrinks every read name along the way.

## Example

Input read name (correction marker `M` = barcode not corrected):

```
GCAGGCTCGACAACGTT_CGACGTATGTCA_M:RUN001:1:1101:1000:2000
```

Output record:

```
QNAME  RUN001:1:1101:1000:2000
CB:Z:GCAGGCTCGACAACGTT   CR:Z:GCAGGCTCGACAACGTT
UB:Z:CGACGTATGTCA        UR:Z:CGACGTATGTCA
```

Input with a correction marker (`16A` = the raw barcode had `A` at 0-based
position 16, corrected to the current base):

```
CATTGCCATGATAACGT_CGACTACATTGA_16A:RUN001:2:1101:1000:2001
```

Output: `CB:Z:CATTGCCATGATAACGT  CR:Z:CATTGCCATGATAACGA` — `CR` is
reconstructed from the correction marker.

## Installation

### Static binary (recommended, zero dependencies)

```bash
./scripts/build_static.sh     # -> ./add_bc_static (~5 MB, no shared libraries)
```

Needs `gcc`, `make`, `cmake`, `tar`, `curl`, `git`. Downloads and builds
libdeflate, xz (liblzma) and htslib 1.24 into `BUILD_DIR`
(default `/tmp/htslib-static-build`).

### From source (dynamic link)

Requires a C compiler and htslib >= 1.10 (developed and tested with 1.24 —
very old distro builds may fail to link, see `docs/DEVELOPMENT.md` §3.1):

```bash
git clone https://github.com/seekgene/bam-tag.git
cd bam-tag
make HTSLIB_PREFIX=/path/to/prefix    # e.g. a conda/micromamba env prefix
```

## Usage

```bash
./add_bc -o out.tagged.bam -t 16 in.bam
./add_bc -T ref.fa -o out.tagged.bam -t 16 in.cram   # CRAM needs a reference
```

| Option | Description |
|---|---|
| `-o FILE` | Output BAM (required; must differ from the input file) |
| `-t N` | Compression threads (default 16, see [Performance](#performance)) |
| `-n N` | Process only the first N records (0 = all; for testing) |
| `-r N` | Print throughput every N records |
| `-k` | Keep the full QNAME (default: trim it) |
| `-T ref.fa` | Reference FASTA (with `.fai`) for CRAM input; not needed for BAM |
| `-V`, `--version` | Print version and linked htslib version |

Input may be BAM or CRAM (auto-detected); **output is always BAM**. CRAM
reading needs a reference: `-T`, or `REF_PATH` / `REF_CACHE` in the
environment, or a CRAM with an embedded reference. Verified with default and
lzma CRAM codecs: output records are identical to BAM input, record by
record (CRAM does not preserve original aux-tag order — a format property).

## Input read-name format

```
<CB>_<UMI>_<corr>:<instrument-run>:<lane>:<flowcell>:<tile>:<x>:<y>
```

| Segment | Meaning | Notes |
|---|---|---|
| `<CB>` | corrected cell barcode | typical 17 bp, variable length |
| `<UMI>` | UMI | typical 12 bp, variable length, never corrected |
| `<corr>` | correction marker | `M`, or `<position><base>` concatenated (see below) |
| `:<...>` | instrument / flowcell / tile / coordinates | unique molecule ID, kept |

Correction marker semantics (positions are 0-based):

- `M` — barcode not corrected, raw barcode == corrected barcode;
- `16A` — the **raw** barcode had `A` at position 16 (correction replaced it
  with the base now seen in `CB`);
- multiple corrections are concatenated, e.g. `16A3G`.

Records whose QNAME does not match this format are **written through
unchanged** (no tags added) and counted in the `skipped` summary line.

## Output tags

| Tag | Meaning | Source |
|---|---|---|
| `CB:Z:` | corrected cell barcode | first QNAME segment |
| `CR:Z:` | raw cell barcode | reconstructed from `CB` + correction marker |
| `UB:Z:` | UMI | second QNAME segment |
| `UR:Z:` | raw UMI | same as `UB` (UMI is not corrected) |

Out-of-range correction positions (possible with variable-length barcodes)
are ignored when reconstructing `CR`.

## Read-name trimming

By default the `<CB>_<UMI>_<corr>:` prefix is removed and the
`<instrument-run>:...:<tile>:<x>:<y>` suffix kept, which is what makes each
molecule unique. The suffix must stay: paired-end read1/read2 pair up through
an identical QNAME, and `samtools markdup` / `sort -n` depend on it. Use
`-k` to keep the full QNAME instead.

On our 1.05B-record dataset, trimmed QNAMEs occurring more than twice
(608 records, 0.03%) were all supplementary alignments (flag `0x800`,
i.e. split/chimeric read parts of the same molecule) — no optical duplicates.

## Performance

Measured on a heavily loaded 256-core shared Linux server, htslib 1.24,
5M-record slice written to a real output file:

| Threads | Throughput |
|---|---|
| `-t 1` | 354k rec/s |
| `-t 8` | 1.66M rec/s |
| **`-t 16`** | **1.99M rec/s** (sweet spot) |
| `-t 32` | 1.83M rec/s (worse — thread contention) |

Memory: 2 MB (`-t 1`) to 6 MB (`-t 16`), constant regardless of file size
(streaming, one reused record buffer, one compression buffer per thread).

Full run on our reference dataset (1.05 billion records, 47.6 GB): roughly
**4–9 minutes** at `-t 16` depending on machine load (retest on an idle
machine: ~5M rec/s).

## Limitations

- QNAME must match `<barcode>_<umi>_<corr>:<...>`; anything else passes
  through untouched and is counted as skipped.
- Barcode / UMI can be up to 254 characters (the BAM QNAME limit); internal
  buffers are 256 bytes.
- Correction markers are `M` or `<position><base>` concatenations
  (0-based); out-of-range positions are ignored during `CR` reconstruction.
- Output is always BAM, even for CRAM input.
- The output file must not be the same path as the input (rejected at
  startup).

## Development

```bash
make test          # functional test suite (synthetic BAM/CRAM fixtures; needs samtools on PATH)
```

- `docs/DEVELOPMENT.md` — design notes, htslib pitfalls, performance analysis
- `.github/workflows/ci.yml` — builds (dynamic + static) and runs the tests
  on every push

## Reporting issues

Please include:

- output of `add_bc --version`,
- a few example read names (QNAMEs only — no sequence data needed),
- the exact command line.

## License

MIT — see [LICENSE](LICENSE). Third-party libraries bundled into the static
binary are listed in [THIRD_PARTY.md](THIRD_PARTY.md).
