#!/usr/bin/env bash
# Run with Python 3 (python-flint) and a C++17 compiler on x86-64.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"${PYTHON:-python3}" -I -B bounds.py "$work/nodes"
"${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra -ffp-contract=off -fno-fast-math harmonic.cpp -o "$work/check"
"$work/check" "$work/nodes"
