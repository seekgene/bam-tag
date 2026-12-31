#!/usr/bin/env bash
# Functional tests for add_bc.
#
# Builds synthetic SAM/BAM/CRAM fixtures, runs the tool over them and asserts
# the resulting tags and read names with samtools.
#
# Environment:
#   ADD_BC    binary under test (default: <repo>/add_bc)
#   SAMTOOLS  samtools executable (default: samtools)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ADD_BC="${ADD_BC:-$ROOT/add_bc}"
SAMTOOLS="${SAMTOOLS:-samtools}"

if [ ! -x "$ADD_BC" ]; then
    echo "error: $ADD_BC not found/executable (build it with: make)" >&2
    exit 1
fi
if ! command -v "$SAMTOOLS" >/dev/null 2>&1; then
    echo "error: samtools not found on PATH (set SAMTOOLS=/path/to/samtools)" >&2
    exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0
fail() { echo "FAIL: $*" >&2; FAIL=$((FAIL + 1)); }
pass() { PASS=$((PASS + 1)); }
expect_eq() {  # <description> <actual> <expected>
    if [ "$2" = "$3" ]; then pass; else fail "$1: got [$2], want [$3]"; fi
}
tag_of() {  # <sam-line> <tag> -> value of TAG:Z:
    printf '%s\n' "$1" | tr '\t' '\n' | grep -m1 "^$2:Z:" | cut -d: -f3- || true
}

echo "== tagging, CR reconstruction and QNAME trimming =="
{
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    rec() { printf '%s\t4\t*\t0\t0\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n' "$1"; }
    rec 'GCAGGCTCGACAACGTT_CGACGTATGTCA_M:RUN001:1:1101:1000:2000'              # no correction
    rec 'CATTGCCATGATAACGT_CGACTACATTGA_16A:RUN001:2:1101:1000:2001'            # one correction
    rec 'CATTGCCATGATAACGT_ACGTACGTACGT_16A3G:RUN001:3:1101:1000:2002'          # two corrections
    rec 'AAAAAACCCC_ACGTACGTACGT_20A:RUN001:4:1101:1000:2003'                   # out-of-range position
    rec 'ACGTACGTACGTACGTACGTACGTACGTAC_ACGTACGTACGT_29G:RUN001:5:1101:1000:2004' # 30bp barcode
    rec 'PLAINREAD:1:1101:1000:2005'                                            # malformed: no underscore
    rec 'ACGTACGTACGTACGTG_ACGTACGTACGT'                                        # no third segment
    rec '_ACGTACGTACGT_M:RUN001:6:1101:1000:2006'                               # empty barcode segment
} > "$TMP/in.sam"

"$SAMTOOLS" view -b -o "$TMP/in.bam" "$TMP/in.sam"
"$ADD_BC" -o "$TMP/out.bam" -t 2 "$TMP/in.bam" 2> "$TMP/stderr.txt"
"$SAMTOOLS" view "$TMP/out.bam" > "$TMP/out.sam"

L1=$(awk -F'\t' '$1=="RUN001:1:1101:1000:2000"' "$TMP/out.sam")
[ -n "$L1" ] || fail "record 1 (trimmed qname) missing"
expect_eq "rec1 CB" "$(tag_of "$L1" CB)" "GCAGGCTCGACAACGTT"
expect_eq "rec1 CR (= CB when M)" "$(tag_of "$L1" CR)" "GCAGGCTCGACAACGTT"
expect_eq "rec1 UB" "$(tag_of "$L1" UB)" "CGACGTATGTCA"
expect_eq "rec1 UR (= UB)" "$(tag_of "$L1" UR)" "CGACGTATGTCA"
expect_eq "rec1 SEQ preserved" "$(printf '%s\n' "$L1" | cut -f10)" "ACGTACGTAC"
expect_eq "rec1 QUAL preserved" "$(printf '%s\n' "$L1" | cut -f11)" "IIIIIIIIII"

L2=$(awk -F'\t' '$1=="RUN001:2:1101:1000:2001"' "$TMP/out.sam")
expect_eq "rec2 CB" "$(tag_of "$L2" CB)" "CATTGCCATGATAACGT"
expect_eq "rec2 CR (A restored at position 16)" "$(tag_of "$L2" CR)" "CATTGCCATGATAACGA"

L3=$(awk -F'\t' '$1=="RUN001:3:1101:1000:2002"' "$TMP/out.sam")
expect_eq "rec3 CR (two corrections)" "$(tag_of "$L3" CR)" "CATGGCCATGATAACGA"

L4=$(awk -F'\t' '$1=="RUN001:4:1101:1000:2003"' "$TMP/out.sam")
expect_eq "rec4 CR (out-of-range position ignored)" "$(tag_of "$L4" CR)" "AAAAAACCCC"

L5=$(awk -F'\t' '$1=="RUN001:5:1101:1000:2004"' "$TMP/out.sam")
expect_eq "rec5 CR (30bp barcode)" "$(tag_of "$L5" CR)" "ACGTACGTACGTACGTACGTACGTACGTAG"

# malformed read names pass through unchanged, without tags
L6=$(awk -F'\t' '$1=="PLAINREAD:1:1101:1000:2005"' "$TMP/out.sam")
[ -n "$L6" ] || fail "record 6 (malformed qname) must still be written"
expect_eq "rec6 no CB added" "$(tag_of "$L6" CB)" ""

L7=$(awk -F'\t' '$1=="ACGTACGTACGTACGTG_ACGTACGTACGT"' "$TMP/out.sam")
expect_eq "rec7 full qname kept (no third segment)" "$(printf '%s\n' "$L7" | cut -f1)" "ACGTACGTACGTACGTG_ACGTACGTACGT"
expect_eq "rec7 CB" "$(tag_of "$L7" CB)" "ACGTACGTACGTACGTG"
expect_eq "rec7 CR (= CB, no marker)" "$(tag_of "$L7" CR)" "ACGTACGTACGTACGTG"

L8=$(awk -F'\t' '$1=="_ACGTACGTACGT_M:RUN001:6:1101:1000:2006"' "$TMP/out.sam")
expect_eq "rec8 empty barcode segment skipped" "$(tag_of "$L8" CB)" ""

expect_eq "skipped count reported" "$(grep -Eo '[0-9]+ skipped' "$TMP/stderr.txt" || true)" "2 skipped"

# output QNAME set: 5 trimmed + 3 untouched originals
diff <(cut -f1 "$TMP/out.sam" | sort) <(printf '%s\n' \
    'RUN001:1:1101:1000:2000' 'RUN001:2:1101:1000:2001' 'RUN001:3:1101:1000:2002' \
    'RUN001:4:1101:1000:2003' 'RUN001:5:1101:1000:2004' 'PLAINREAD:1:1101:1000:2005' \
    'ACGTACGTACGTACGTG_ACGTACGTACGT' '_ACGTACGTACGT_M:RUN001:6:1101:1000:2006' | sort) >/dev/null \
    || fail "output QNAME set mismatch"

echo "== -k keeps the full QNAME =="
"$ADD_BC" -k -o "$TMP/out_keep.bam" -t 2 "$TMP/in.bam" 2>/dev/null
"$SAMTOOLS" view "$TMP/out_keep.bam" > "$TMP/out_keep.sam"
LK=$(awk -F'\t' '$1=="CATTGCCATGATAACGT_CGACTACATTGA_16A:RUN001:2:1101:1000:2001"' "$TMP/out_keep.sam")
[ -n "$LK" ] || fail "-k must keep the full qname"
expect_eq "-k CR" "$(tag_of "$LK" CR)" "CATTGCCATGATAACGA"

echo "== CLI behaviour =="
if "$ADD_BC" "$TMP/in.bam" >/dev/null 2>&1; then fail "missing -o must be an error"; else pass; fi
cp "$TMP/in.bam" "$TMP/same.bam"
if "$ADD_BC" -o "$TMP/same.bam" "$TMP/same.bam" >/dev/null 2>&1; then fail "in == out must be an error"; else pass; fi
"$ADD_BC" --version | grep -Eq '^add_bc [0-9]+\.[0-9]+.*htslib' && pass || fail "--version output"

echo "== CRAM input =="
awk 'BEGIN { s = ""; for (i = 0; i < 250; i++) s = s "ACGT"; print ">chr1"; print s }' > "$TMP/ref.fa"
"$SAMTOOLS" faidx "$TMP/ref.fa"
{
    printf '@HD\tVN:1.6\tSO:unsorted\n'
    printf '@SQ\tSN:chr1\tLN:1000\n'
    printf '%s\t0\tchr1\t5\t30\t50M\t*\t0\t0\t%s\t%s\n' \
        'GCAGGCTCGACAACGTT_CGACGTATGTCA_M:RUN001:7:1101:1000:2007' \
        'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC' \
        'IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII'
} > "$TMP/cram.sam"
"$SAMTOOLS" view -C -T "$TMP/ref.fa" -o "$TMP/in.cram" "$TMP/cram.sam"
"$ADD_BC" -T "$TMP/ref.fa" -o "$TMP/out_from_cram.bam" -t 2 "$TMP/in.cram" 2>/dev/null
"$SAMTOOLS" view "$TMP/out_from_cram.bam" > "$TMP/out_from_cram.sam"
LC=$(awk -F'\t' '$1=="RUN001:7:1101:1000:2007"' "$TMP/out_from_cram.sam")
[ -n "$LC" ] || fail "CRAM-derived record missing"
expect_eq "cram CB" "$(tag_of "$LC" CB)" "GCAGGCTCGACAACGTT"
expect_eq "cram CR" "$(tag_of "$LC" CR)" "GCAGGCTCGACAACGTT"
expect_eq "cram SEQ preserved" "$(printf '%s\n' "$LC" | cut -f10)" \
    "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC"
expect_eq "cram qname trimmed" "$(printf '%s\n' "$LC" | cut -f1)" "RUN001:7:1101:1000:2007"

echo
if [ "$FAIL" -eq 0 ]; then
    echo "ALL TESTS PASSED ($PASS assertions)"
else
    echo "$FAIL test(s) FAILED, $PASS passed" >&2
    exit 1
fi
