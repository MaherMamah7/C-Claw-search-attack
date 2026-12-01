#!/bin/sh
# Per-call micro-benchmarks on P1 = 165*2^45-1 behind Table 2 (top block, the
# "no lazy" row and the exponentiation counts) and Table 3 (torus splitting).
# Same protocol as tools/micro_tables.sh: 128 supersingular j-invariants per
# pool, 3 process runs per configuration, report the minimum; nothing else
# running.  Writes results/micro_mw_P1.txt and results/micro_torus_P1.txt.
#     sh tools/micro_P1.sh
cd "$(dirname "$0")/.." || exit 1
make bench_mw bench_torus gs >/dev/null || { echo "build failed"; exit 1; }
set -- $(awk '$1=="P1"{print $2" "$3" "$4" "$5}' results/start_curves.txt)
P=$1; S=$2; JA=$3; JB=$4
{
  echo "=== Table 2 micro-benchmarks: m-way character splitting, prime P1 = $P (s=$S) ==="
  echo "--- bench_mw, m = 2,4,8,16,32, default configuration (lazy on), 3 runs ---"
  for r in 1 2 3; do echo "[run $r]"; BENCH_MS=2,4,8,16,32 ./bench_mw "$P" "$S" "$JA" "$JB"; done
  echo "--- bench_mw, CLAW_LAZY=0, 3 runs ---"
  for r in 1 2 3; do echo "[run $r]"; CLAW_LAZY=0 BENCH_MS=4,8,16,32 ./bench_mw "$P" "$S" "$JA" "$JB"; done
  echo "--- bench_mw, CLAW_CHAIN=0 (addition chain disabled), 3 runs ---"
  for r in 1 2 3; do echo "[run $r]"; CLAW_CHAIN=0 BENCH_MS=2,4 ./bench_mw "$P" "$S" "$JA" "$JB"; done
  echo "--- gs: primitive operation costs and the gcd/squaring ratio, lazy on and off ---"
  for r in 1 2 3; do echo "[run $r]"; PP=$P SS=$S ./gs; done
  for r in 1 2 3; do echo "[run $r, CLAW_LAZY=0]"; PP=$P SS=$S CLAW_LAZY=0 ./gs; done
  echo "=== END micro_mw_P1 ==="
} > results/micro_mw_P1.txt 2>&1
{
  echo "=== Table 3 micro-benchmarks: torus splitting, prime P1 = $P (s=$S) ==="
  echo "--- bench_torus (FLINT / binary / m=4 / torus), 3 runs ---"
  for r in 1 2 3; do echo "[run $r]"; ./bench_torus "$P" "$S" "$JA" "$JB"; done
  echo "=== END micro_torus_P1 ==="
} > results/micro_torus_P1.txt 2>&1
echo "wrote results/micro_mw_P1.txt and results/micro_torus_P1.txt"
