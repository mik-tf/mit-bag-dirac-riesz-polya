#!/usr/bin/env bash
# Build the C99 certifier into the given scratch directory and print its output.
set -euo pipefail
OUT="$(cd "$1" && pwd)"
cd "$(dirname "$0")"
gcc -std=gnu99 -march=x86-64 -ffp-contract=off -mno-fma -Wall -O2 cert_mitbag.c -o "$OUT/cert_O2" -lm
"$OUT/cert_O2"
