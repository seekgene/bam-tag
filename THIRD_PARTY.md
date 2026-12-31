# Third-party components

`add_bc` builds on the following libraries. When distributing the statically
linked `add_bc_static` binary (see `scripts/build_static.sh`), their licenses
apply to the combined work.

| Component | Role | License | Source |
|---|---|---|---|
| htslib | BAM/CRAM I/O | MIT | https://github.com/samtools/htslib |
| libdeflate | fast DEFLATE compression | MIT | https://github.com/ebiggers/libdeflate |
| xz / liblzma | LZMA codec for CRAM | public domain (library) | https://tukaani.org/xz/ |
| zlib | DEFLATE | zlib license | https://zlib.net |

Note: the `xz-utils` command-line tools are GPL-2.0-or-later, but only the
`liblzma` library is linked here.
