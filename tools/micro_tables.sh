#!/bin/sh
# Per-call micro-benchmarks behind paper Tables 2 and 4, with
#     P2g = 2^52 - 173 = 4503599627370323   (s=2, generic)
# replacing the old
#     p52 = 2^52 +  55 = 4503599627370551
# which was dropped because its binary expansion is sparse (popcount 6 of 53
# bits, against 48 of 52 for P2g), making exponentiations unusually cheap.
#
# Writes results/micro_mw_P2g.txt (Table 2) and results/micro_closed.txt
# (Table 4).  The old p52 outputs are left untouched.
#
# Protocol, identical to the earlier p52/P1 batches:
#   - 128 supersingular j-invariants per pool (deterministic 2-isogeny walk,
#     FNV fingerprint printed so pools can be compared across runs)
#   - 3 full process runs per configuration; each run is itself a best-of-3
#     over an adaptively repeated inner loop.  Report the minimum.
#   - lazy reduction left ON (the default) unless a row says CLAW_LAZY=0
#   - one timing job at a time, nothing else running (busy_check)
#
# Start with:
#     caffeinate -i nohup ./tools/micro_tables.sh > micro.log 2>&1 &
# Optionally restrict to parts:
#     ./tools/micro_tables.sh micro_mw_P2g
cd "$(dirname "$0")/.." || exit 1
mkdir -p results
ts(){ date "+%Y-%m-%d %H:%M:%S"; }

WANT="$*"
want_part(){
  [ -z "$WANT" ] && return 0
  for w in $WANT; do case "$1" in $w) return 0;; esac; done
  return 1
}
getj(){ awk -v n="$1" '$1==n{print $2" "$3" "$4" "$5}' results/start_curves.txt; }

# Refuse to run if any other measurement process is alive.  Binaries are
# matched by exact process name so an editor holding a file open cannot
# trigger a false positive.
busy_check(){
  busy=""
  for n in claw claw_prof claw_orig test_list test_list_prof test_rootmont \
           test_lazy bench_torus bench_closed bench_mw gs; do
    for q in $(pgrep -x "$n" 2>/dev/null); do
      [ "$q" = "$$" ] && continue
      busy="$busy $n($q)"
    done
  done
  for q in $(pgrep -f 'c4_attack' 2>/dev/null); do
    [ "$q" = "$$" ] && continue
    busy="$busy c4_attack($q)"
  done
  for q in $(pgrep -f 'run_batch\.sh' 2>/dev/null); do
    [ "$q" = "$$" ] && continue
    busy="$busy run_batch($q)"
  done
  if [ -n "$busy" ]; then
    echo "$(ts) ABORT: another measurement process is already running:$busy"
    exit 1
  fi
}

run_part(){
  name=$1; shift
  f="results/$name.txt"
  want_part "$name" || return 0
  if [ -f "$f" ] && grep -q "=== END $name ===" "$f"; then
    echo "$(ts) SKIP  $name  (already complete)"; return 0
  fi
  busy_check
  echo "$(ts) START $name"
  : > "$f"
  if "$@" >> "$f" 2>&1; then
    echo "=== END $name ===" >> "$f"
    echo "$(ts) DONE  $name"
  else
    echo "$(ts) FAIL  $name  (no END marker; will be retried on restart)"
  fi
}

# ---- 2-adic / 3-adic facts about q-1 = p^2-1, and the resulting max m ----
pfacts(){   # pfacts <name> <p> <s>
  python3 - "$1" "$2" "$3" <<'PY'
import sys
name,p,s=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
def v(n,l):
    k=0
    while n%l==0: n//=l; k+=1
    return k
q=p*p-1
v2m,v2p,v2q,v3q=v(p-1,2),v(p+1,2),v(q,2),v(q,3)
maxm=1<<v2q
print("prime        %s = %d  (2^%.2f, popcount %d of %d bits)"
      % (name,p,p.bit_length()-1+0.0,bin(p).count('1'),p.bit_length()))
print("non-square   s = %d" % s)
print("p mod 4      %d        p mod 3 = %d" % (p%4,p%3))
print("v2(p-1)      %d" % v2m)
print("v2(p+1)      %d" % v2p)
print("v2(q-1)      %d   ->  largest usable split width m = %d" % (v2q,maxm))
print("v3(q-1)      %d   ->  %s" % (v3q,
      "one cube root per cubic (no 3-Sylow correction)" if v3q==1
      else "cube roots need the 3-Sylow correction (%d extra F_q inversions)" % v3q))
PY
}

# ---------------- Table 2: m-way character splitting on P2g ----------------
part_mw_P2g(){
  set -- $(getj P2g); P=$1; S=$2; JA=$3; JB=$4
  echo "=== Table 2 micro-benchmarks: m-way character splitting, prime P2g ==="
  echo
  echo "machine      $(uname -m) $(uname -s) $(uname -r), $(sysctl -n hw.ncpu) cpus"
  echo "compiler     $(cc --version 2>&1 | head -1)"
  echo "flint        $(pkg-config --modversion flint 2>/dev/null)"
  echo "binary       bench_mw, built $(date -r bench_mw '+%Y-%m-%d %H:%M:%S' 2>/dev/null)"
  echo "harness      bench_mw p s ja jb   (specialization hoisted out of the"
  echo "             timed loop; root sets verified against roots_mont_auto)"
  echo "pool         128 supersingular j-invariants per degree"
  echo "degrees      l = 5,7,11,13,19,31  (deg Phi_l in U = l+1 = 6,8,12,14,20,32)"
  echo "repetitions  3 process runs, each internally best-of-3; take the minimum"
  echo "lazy         on (default) for the timing tables; a CLAW_LAZY=0 gs row below"
  echo "baseline     'base CZ' = roots_mont = binary character splitting, i.e."
  echo "             classical Cantor-Zassenhaus (this is exactly m=2 without"
  echo "             the m-way machinery)"
  echo
  pfacts P2g "$P" "$S"
  echo
  echo "NOTE  P2g admits m <= 8 only.  m=16 and m=32 do not divide q-1 and are"
  echo "      reported as n/a by the harness.  The old p52 had v2(q-1)=4 and so"
  echo "      allowed m up to 16; the widest comparison available on P2g is"
  echo "      m=4 against m=8."
  echo
  echo "--- bench_mw, m = 2,4,8,16,32, default configuration, 3 runs ---"
  for r in 1 2 3; do
    echo "[run $r]"
    BENCH_MS=2,4,8,16,32 ./bench_mw "$P" "$S" "$JA" "$JB" || return 1
  done
  echo
  echo "--- bench_mw with CLAW_CHAIN=0, 3 runs ---"
  echo "(P2g has p+1 = 4*(2^50-43), so the addition-chain exponentiation gate"
  echo " is closed anyway; these runs confirm the chain contributes nothing,"
  echo " i.e. the P2g speedups are multi-way splitting alone.)"
  for r in 1 2 3; do
    echo "[run $r]"
    CLAW_CHAIN=0 BENCH_MS=2,4,8,16,32 ./bench_mw "$P" "$S" "$JA" "$JB" || return 1
  done
  echo
  echo "--- gs: primitive operation costs and the gcd/squaring ratio, P2g ---"
  echo "(the gcd/squaring ratio is what sets the optimal m: each extra"
  echo " character class costs one gcd, each exponent halving saves squarings)"
  echo "[lazy on, 3 runs]"
  for r in 1 2 3; do echo "[run $r]"; PP=$P SS=$S ./gs || return 1; done
  echo "[CLAW_LAZY=0, 3 runs]"
  for r in 1 2 3; do echo "[run $r]"; PP=$P SS=$S CLAW_LAZY=0 ./gs || return 1; done
  echo
  echo "--- gs on P1 for reference (unchanged row, not re-tabulated) ---"
  set -- $(getj P1); P1P=$1; P1S=$2
  for r in 1 2 3; do echo "[run $r]"; PP=$P1P SS=$P1S ./gs || return 1; done
}

# ------------- Table 4: closed forms for l=2,3 on three primes -------------
part_closed(){
  echo "=== Table 4 micro-benchmarks: closed-form root finding, l = 2 and 3 ==="
  echo
  echo "machine      $(uname -m) $(uname -s) $(uname -r), $(sysctl -n hw.ncpu) cpus"
  echo "compiler     $(cc --version 2>&1 | head -1)"
  echo "flint        $(pkg-config --modversion flint 2>/dev/null)"
  echo "binary       bench_closed, built $(date -r bench_closed '+%Y-%m-%d %H:%M:%S' 2>/dev/null)"
  echo "harness      bench_closed p s ja jb"
  echo "pool         128 (j, parent j) pairs per l, built by walking"
  echo "             l-isogenies so every entry has a genuine l-isogenous"
  echo "             parent; root sets verified against roots_mont_auto"
  echo "repetitions  3 process runs, each internally best-of-3; take the minimum"
  echo "lazy         on (default)"
  echo
  echo "cases    closed(parent)   closed form with the known root supplied"
  echo "                          (deflate by (U - j_parent), then Cardano for"
  echo "                          l=2 / Ferrari for l=3 on what remains)"
  echo "         closed(general)  same closed form, no known root"
  echo "         torus            roots_mont_torus (needs v2(p+1)>=4, p=3 mod 4)"
  echo "         m=4              roots_mont_mwq at the default split width,"
  echo "                          i.e. what the closed forms are compared against"
  echo "columns  sqrt/cal, cbrt/cal, Finv/cal are fp2_sqrt, fp2_cbrt and F_q"
  echo "         inversion counts per call, averaged over the pool"
  echo
  for N in P1 P2g P7; do
    set -- $(getj "$N"); P=$1; S=$2; JA=$3; JB=$4
    echo "################ $N ################"
    pfacts "$N" "$P" "$S"
    case $N in
      P1)  echo "role         torus-applicable, v3(q-1)=1  (unchanged reference row)";;
      P2g) echo "role         generic, no torus, v3(q-1)=1  (replaces p52)";;
      P7)  echo "role         torus-applicable, v3(q-1)=2  (carries the 3-Sylow"
           echo "             correction; its cost per cube root is the P7-minus-P1"
           echo "             difference on the l=3 rows)";;
    esac
    echo
    for r in 1 2 3; do
      echo "[run $r]"
      ./bench_closed "$P" "$S" "$JA" "$JB" || return 1
    done
    echo
    echo "--- gs on $N: F_q inversion cost, for pricing the cube-root correction ---"
    for r in 1 2 3; do echo "[run $r]"; PP=$P SS=$S ./gs || return 1; done
    echo
  done
  echo "################ share of root-findings with a known root ################"
  echo "(fraction of l=2 / l=3 closed-form calls during a real list build that"
  echo " arrive with the parent j already known; 'fallback' counts calls that"
  echo " dropped back to the generic splitter)"
  echo
  echo "NOTE  CLAW_FLAT=1 is required here: list_build only calls"
  echo "      roots_mont_init() when the flat backend is selected, and without"
  echo "      that init CLOSED_OK stays 0, so roots_closed() returns -1 on every"
  echo "      call and all per-l counters read zero.  The first and the second"
  echo "      line of each pair below are the B=19,X=503 reference point and the"
  echo "      prime's own attack parameters."
  echo
  for spec in "P1 19 503" "P2g 19 503" "P7 19 503" "P1 7 1000" "P2g 7 958" "P7 6 547"; do
    set -- $spec; N=$1; B=$2; X=$3
    set -- $(getj "$N"); P=$1; S=$2; JA=$3; JB=$4
    echo "--- $N  B=$B X=$X ---"
    CLAW_FLAT=1 CLAW_CFSTATS=1 ./test_list "$P" "$S" "$JA" "$JB" "$B" "$X" 2>&1 >/dev/null || return 1
  done
}

busy_check
echo "$(ts) building (no relink while anything is running: busy_check ran first)"
make bench_mw bench_closed gs test_list >/dev/null 2>&1 \
  || { echo "$(ts) BUILD FAILED"; exit 1; }

run_part micro_mw_P2g  part_mw_P2g
run_part micro_closed  part_closed
echo "$(ts) all requested parts finished"
