#!/bin/bash
# Reproduces Table tab:order: top block (experiment parameters) and bottom block (attack parameters).
# Counts depend only on (B, X); the ratios use R(l) = (l+1)^2 and (l+1)^log2(3).
#   ./run_table.sh             top block and p = 2^128, 2^192, 2^251, 2^256 (about 15 seconds)
#   ./run_table.sh 325 382     also p = 2^325 and 2^382 (about 10 minutes and 7 hours on one core)
set -e
gcc -O2 -o ordercost ordercost.c -lm
echo "== experiment parameters"
for bx in "6 547" "7 1000" "7 1627" "7 1707" "19 503" "31 1661"; do ./ordercost $bx; done
echo "== attack parameters (natural log in B)"
python3 params.py 128 192 251 256 "$@" | while read bits B X; do echo -n "p=2^$bits: "; ./ordercost $B $X; done
