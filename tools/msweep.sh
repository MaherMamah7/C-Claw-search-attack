#!/bin/sh
# m-sweep (m = 4, 8, 16) with lazy as configured and with lazy forced off.
# usage: msweep.sh NAME p s ja jb
NAME=$1; P=$2; S=$3; JA=$4; JB=$5
echo "=== m-sweep  $NAME  p=$P s=$S   (m = 4, 8, 16)"
for r in 1 2 3; do
  echo "[lazy as configured, run $r]"
  BENCH_MS=4,8,16 ./bench_mw "$P" "$S" "$JA" "$JB"
done
for r in 1 2 3; do
  echo "[CLAW_LAZY=0, run $r]"
  CLAW_LAZY=0 BENCH_MS=4,8,16 ./bench_mw "$P" "$S" "$JA" "$JB"
done
