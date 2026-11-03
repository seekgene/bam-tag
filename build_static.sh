#!/usr/bin/env bash
# 构建静态 add_bc_static(单文件、无动态库依赖),支持 BAM 与 CRAM 输入。
#
# 依赖工具:gcc, make, cmake, tar, curl, git
# 说明:htslib 1.24 静态链接需要 libdeflate / liblzma / libbz2 / libz 的 .a。
#   1) 编译 libdeflate 得到 libdeflate.a;
#   2) 编译 xz(liblzma)得到 liblzma.a(CRAM 的 lzma codec);
#   3) 重编 htslib(仅禁用 bz2;CRAM 3.x 基本不用 bz2,如需可补 libbz2.a);
#   4) 静态链接 add_bc.c。
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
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

# ---------- 2. liblzma(CRAM 的 lzma codec) ----------
XZ_DIR="$WORK/xz-$XZ_VER"
XZ_PREFIX="$WORK/xz-prefix"
if [ ! -f "$XZ_PREFIX/lib/liblzma.a" ]; then
    if [ ! -d "$XZ_DIR" ]; then
        curl -sL -o "xz-$XZ_VER.tar.gz" \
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

# ---------- 3. htslib(静态) ----------
HTSLIB_DIR="$WORK/htslib-$HTSLIB_VER"
if [ ! -f "$HTSLIB_DIR/libhts.a" ]; then
    if [ ! -d "$HTSLIB_DIR" ]; then
        curl -sL -o "htslib-$HTSLIB_VER.tar.bz2" \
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

# ---------- 4. 静态链接 ----------
gcc -O3 -static -o "$HERE/add_bc_static" "$HERE/add_bc.c" \
    -I"$HTSLIB_DIR" \
    "$HTSLIB_DIR/libhts.a" \
    "$LIBDEFLATE_BUILD/libdeflate.a" \
    "$XZ_PREFIX/lib/liblzma.a" \
    -lz -lm -lpthread -ldl

echo "OK -> $HERE/add_bc_static"
file "$HERE/add_bc_static"
