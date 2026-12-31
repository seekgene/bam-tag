#!/usr/bin/env bash
# Build add_bc_static: a statically linked, single-file binary with no
# shared-library dependencies, supporting both BAM and CRAM input.
#
# Requirements: gcc, make, cmake, tar, curl, git
#
# Statically linking htslib needs .a archives for libdeflate / liblzma / libz
# (bz2 is disabled here; CRAM 3.x rarely uses it — add a libbz2.a if you ever
# need bz2-compressed CRAM):
#   1) build libdeflate -> libdeflate.a
#   2) build xz (liblzma) -> liblzma.a (needed for CRAM's lzma codec)
#   3) rebuild htslib with --disable-bz2 --with-libdeflate
#   4) statically link add_bc.c against all of the above
#
# Build products are cached in BUILD_DIR (default: /tmp/htslib-static-build).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"
WORK="${BUILD_DIR:-/tmp/htslib-static-build}"
HTSLIB_VER="1.24"
XZ_VER="5.6.3"

mkdir -p "$WORK"
cd "$WORK"

# ---------- 1. libdeflate ----------
LIBDEFLATE_SRC="$WORK/libdeflate-src"
LIBDEFLATE_BUILD="$WORK/libdeflate-build"
if [ ! -f "$LIBDEFLATE_BUILD/libdeflate.a" ]; then
    [ -d "$LIBDEFLATE_SRC" ] || git clone --depth 1 https://github.com/ebiggers/libdeflate.git "$LIBDEFLATE_SRC"
    cmake -S "$LIBDEFLATE_SRC" -B "$LIBDEFLATE_BUILD" \
        -DCMAKE_BUILD_TYPE=Release -DLIBDEFLATE_BUILD_TESTS=OFF
    cmake --build "$LIBDEFLATE_BUILD" -j"$(nproc)"
fi

# ---------- 2. liblzma (CRAM's lzma codec) ----------
XZ_DIR="$WORK/xz-$XZ_VER"
XZ_PREFIX="$WORK/xz-prefix"
if [ ! -f "$XZ_PREFIX/lib/liblzma.a" ]; then
    if [ ! -d "$XZ_DIR" ]; then
        curl -sL --retry 3 --connect-timeout 30 -o "xz-$XZ_VER.tar.gz" \
            "https://github.com/tukaani-project/xz/releases/download/v$XZ_VER/xz-$XZ_VER.tar.gz"
        tar xzf "xz-$XZ_VER.tar.gz"
    fi
    (
        cd "$XZ_DIR"
        ./configure --prefix="$XZ_PREFIX" --disable-shared --enable-static \
            --disable-xz --disable-xzdec --disable-lzmadec --disable-lzmainfo \
            --disable-scripts --disable-doc
        make -j"$(nproc)"
        make install
    )
fi

# ---------- 3. htslib (static) ----------
HTSLIB_DIR="$WORK/htslib-$HTSLIB_VER"
if [ ! -f "$HTSLIB_DIR/libhts.a" ]; then
    if [ ! -d "$HTSLIB_DIR" ]; then
        curl -sL --retry 3 --connect-timeout 30 -o "htslib-$HTSLIB_VER.tar.bz2" \
            "https://github.com/samtools/htslib/releases/download/$HTSLIB_VER/htslib-$HTSLIB_VER.tar.bz2"
        tar xjf "htslib-$HTSLIB_VER.tar.bz2"
    fi
    (
        cd "$HTSLIB_DIR"
        CPPFLAGS="-I$LIBDEFLATE_SRC -I$XZ_PREFIX/include" \
        LDFLAGS="-L$LIBDEFLATE_BUILD -L$XZ_PREFIX/lib" \
            ./configure --disable-bz2 --with-libdeflate
        make -j"$(nproc)" libhts.a
    )
fi

# ---------- 4. static link ----------
gcc -O3 -Wall -Wextra -static -o "$ROOT/add_bc_static" "$ROOT/add_bc.c" \
    -I"$HTSLIB_DIR" \
    "$HTSLIB_DIR/libhts.a" \
    "$LIBDEFLATE_BUILD/libdeflate.a" \
    "$XZ_PREFIX/lib/liblzma.a" \
    -lz -lm -lpthread -ldl

echo "OK -> $ROOT/add_bc_static"
file "$ROOT/add_bc_static"
