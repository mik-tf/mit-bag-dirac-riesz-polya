#!/usr/bin/env bash
# Rebuild and rerun everything; the six independent parts run side by side.
# BUILD is a scratch directory for the binaries.
set -euo pipefail
cd "$(dirname "$0")"
BUILD="${BUILD:?set BUILD to a scratch directory}"
mkdir -p out
F="-std=gnu99 -march=x86-64 -ffp-contract=off -mno-fma -Wall"
pids=()
for OPT in -O0 -O2; do
  O="${OPT#-}"
  gcc $F "$OPT" cert_mitbag.c -o "$BUILD/cert_$O" -lm
  echo "$O fused=$(objdump -d "$BUILD/cert_$O" | grep -ciE 'vfn?m(add|sub)' || true) sqrt=$(objdump -d "$BUILD/cert_$O" | grep -ciE 'sqrt[sp][sd]' || true)"
  "$BUILD/cert_$O" > "out/cert_mitbag_$O.txt" & pids+=($!)
done
for s in cert_tail cert_riesz_ratio check_lemmas check_lemma_d; do
  python3 "$s.py" > "out/$s.txt" & pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done   # a failing part stops the script
cmp out/cert_mitbag_O0.txt out/cert_mitbag_O2.txt   # stops the script if the two builds differ
H="$(sha256sum out/cert_mitbag_O2.txt | cut -d' ' -f1)"
echo "-O0 == -O2 (byte-identical output, SHA-256 $H)" | tee out/O0_O2_identity.txt
sha256sum cert_mitbag.c cert_tail.py cert_riesz_ratio.py out/*.txt > SHA256SUMS
