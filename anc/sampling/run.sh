#!/usr/bin/env bash
# Optional Monte Carlo runs. These are separate from the proof.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"${CXX:-g++}" -std=c++17 -O3 -march=native -Wall -Wextra sample.cpp -o "$work/sample"
sample_row() {
    local data="$work/$1.dat"
    shift
    "$work/sample" "$@" > "$data"
    "${PYTHON:-python3}" -I -B table.py "$data"
}
# name, width, horizontal offset, words, chains, centres, spacing, blocks, length, seed
sample_row 3one         3 1 +   +   20 400 45 16  36 160301
sample_row 3two         3 1 ++  ++  20 400 60 16  64 160302
sample_row 3constant    3 1 +++ +++ 20 400 75 16  96 160303
sample_row 4constant    4 1 +++ +++ 20 260 80 16 200 160403
sample_row 4alternating 4 1 +-+ +-+ 20 260 80 16 240 160413
sample_row 4mixed       4 1 +-+ +++ 20 260 80 16 200 160423
