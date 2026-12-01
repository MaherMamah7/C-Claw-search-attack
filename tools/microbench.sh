#!/bin/sh
# Root-finding microbenchmarks for one prime: 3 runs each of bench_torus
# (FLINT / binary / m=4 / torus + torus trie stats) and bench_closed
# (the four closed-form cases vs torus and m=4).
# usage: microbench.sh NAME p s ja jb special|generic
NAME=$1; P=$2; S=$3; JA=$4; JB=$5; KIND=$6
echo "=== microbenchmarks  $NAME  p=$P s=$S ($KIND)"
echo "--- bench_torus (FLINT / binary / m=4 / torus), 3 runs ---"
for r in 1 2 3; do echo "[run $r]"; ./bench_torus "$P" "$S" "$JA" "$JB"; done
echo "--- bench_closed (closed forms, 4 cases), 3 runs ---"
for r in 1 2 3; do echo "[run $r]"; ./bench_closed "$P" "$S" "$JA" "$JB"; done
