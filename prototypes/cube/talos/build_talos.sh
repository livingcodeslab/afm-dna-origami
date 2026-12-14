#!/bin/sh
# Build the gfortran-compatible TALOS binary.
# Usage: ./build_talos.sh [TALOS source dir]
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=${1:-"$HERE/TALOS-src"}
if [ ! -d "$SRC" ]; then
    git clone --depth 1 https://github.com/lcbb/TALOS.git "$SRC"
fi
cd "$SRC"
if [ ! -f .talos_patched ]; then
    patch -p1 < "$HERE/talos-gfortran.patch"
    touch .talos_patched
fi
cd src
make -f Makefile.talos -j1
