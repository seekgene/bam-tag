#!/usr/bin/env bash
# 构建静态 add_bc_static(单文件、无动态库依赖)。
#
# 依赖工具:gcc, make, cmake, tar, curl, git
# 说明:htslib 1.24 静态链接原本缺 libdeflate.a / liblzma.a;本脚本
#   1) 编译 libdeflate 得到 libdeflate.a;
#   2) 重编 htslib --disable-lzma --disable-bz2(BAM 不需要这两个,仅 CRAM 用);
#   3) 静态链接 add_bc.c。
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="${BUILD_DIR:-/tmp/htslib-static-build}"
HTSLIB_VER="1.24"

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

# ---------- 2. htslib(静态) ----------
HTSLIB_DIR="$WORK/htslib-$HTSLIB_VER"
if [ ! -f "$HTSLIB_DIR/libhts.a" ]; then
    if [ ! -d "$HTSLIB_DIR" ]; then
        curl -sL -o "htslib-$HTSLIB_VER.tar.bz2" \
            "https://github.com/samtools/htslib/releases/download/$HTSLIB_VER/htslib-$HTSLIB_VER.tar.bz2"
        tar xjf "htslib-$HTSLIB_VER.tar.bz2"
    fi
    (
        cd "$HTSLIB_DIR"
        CPPFLAGS="-I$LIBDEFLATE_SRC" LDFLAGS="-L$LIBDEFLATE_BUILD" \
            ./configure --disable-lzma --disable-bz2 --with-libdeflate
        make -j"$(nproc)" libhts.a
    )
fi

# ---------- 3. 静态链接 ----------
gcc -O3 -static -o "$HERE/add_bc_static" "$HERE/add_bc.c" \
    -I"$HTSLIB_DIR" \
    "$HTSLIB_DIR/libhts.a" \
    "$LIBDEFLATE_BUILD/libdeflate.a" \
    -lz -lm -lpthread -ldl

echo "OK -> $HERE/add_bc_static"
file "$HERE/add_bc_static"
