#!/bin/sh
# Run a TALOS cube design.
# Usage: TALOS_SRC=/path/to/TALOS ./run_talos.sh <1|2|3|4|5> <outdir>
# 1=42 bp (14.28 nm), 2=63 bp (21.42 nm), 3=84 bp (28.56 nm), etc.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
TALOS_SRC=${TALOS_SRC:-"$HERE/TALOS-src"}
D=$1
OUT=$2
mkdir -p "$OUT"
WORK=$(mktemp -d)
cp "$TALOS_SRC/make/env.txt" "$WORK/"
cp -r "$TALOS_SRC/make/input" "$WORK/"
(cd "$WORK" && printf "2\n1\n1\n$D\n" | "$TALOS_SRC/src/TALOS" > run.log 2>&1)
cp "$WORK/output/"* "$OUT/"
rm -rf "$WORK"
echo "TALOS outputs in $OUT"
