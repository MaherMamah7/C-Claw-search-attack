#!/bin/sh
# Remaining measurement batch (P2-P6).  Start with:
#     caffeinate -i nohup ./run_batch.sh > batch.log 2>&1 &
#
# Optionally restrict to some parts:
#     caffeinate -i nohup ./run_batch.sh 'attack_*' > batch.log 2>&1 &
#
# One timing job at a time, in priority order.  Each part writes
# results/<part>.txt and is skipped if that file already ends with its
# "=== END <part> ===" marker, so the batch can be stopped and restarted.
#
# Already done and NOT redone here: the whole P1 batch, the binary list
# builds on P1, and the start curves (kept in ~/results).
# The P5 attack IS redone (part 1b): the earlier run was contaminated by a
# second concurrent attack process writing the same file.
cd "$(dirname "$0")" || exit 1
mkdir -p results

ts(){ date "+%Y-%m-%d %H:%M:%S"; }

# Optional part selection.  With no arguments every part runs, in priority
# order (the five attacks first).  With arguments, only matching parts run;
# shell globs are allowed, e.g.
#     ./run_batch.sh attack_P3 attack_P5     # just those two
#     ./run_batch.sh 'attack_*'              # all five attacks
#     ./run_batch.sh 'list_*' 'micro_*'      # the smaller parts later
WANT="$*"
want_part(){
  [ -z "$WANT" ] && return 0
  for w in $WANT; do case "$1" in $w) return 0;; esac; done
  return 1
}

# ---- start curves (Sage seed 31337); copied from ~/results if available ----
if [ ! -f results/start_curves.txt ]; then
  if [ -f "$HOME/results/sj.txt" ]; then
    cp "$HOME/results/sj.txt" results/start_curves.txt
  else
    cat > results/start_curves.txt <<'EOF'
P2 4503599627370551 7 713157193947562 570551141327721
P5 108086391056891903 5 13843004511518907 101972836205802451
P6 144115188075855859 2 116669965880080336 44803625771159091
P3 7349874591868649471 7 5937515966769481042 5625694667757816176
P4 9223372036854775643 2 8604255184401405678 6363577736778258967
EOF
  fi
fi
getj(){ awk -v n="$1" '$1==n{print $2" "$3" "$4" "$5}' results/start_curves.txt; }

# Refuse to run if any other measurement process is alive.  Parts are
# sequential, so at this point none of our own children should be running;
# anything found is a foreign job that would contaminate the timings.
# (Binaries are matched by exact process name, so an editor holding a file
# open cannot trigger a false positive.)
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
  if [ -n "$busy" ]; then
    echo "$(ts) ABORT: another measurement process is already running:$busy"
    echo "$(ts) stop it first, then restart this script (finished parts are skipped)"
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

echo "$(ts) building"
make claw test_list test_list_prof test_rootmont bench_torus bench_closed bench_mw >/dev/null 2>&1 \
  || { echo "$(ts) BUILD FAILED"; exit 1; }
echo "$(ts) build ok"

ATK=tools/c4_attack.sage
LB=tools/list_builds.py
CK=tools/correctness.py
PF=tools/profile_run.py

# ============ 1. P3 attack (63-bit special) ============
set -- $(getj P3); run_part attack_P3 env CFG_TORUS=1 sage $ATK "$1" "$2" 8 3514 40

# ============ 1b. P5 attack (57-bit special) -- REDONE =================
# The earlier P5 result is void: two attack processes ran concurrently and
# wrote the same output file, so both timings were contended.
set -- $(getj P5); run_part attack_P5 env CFG_TORUS=1 sage $ATK "$1" "$2" 7 1627 40

# ============ 2. P4 attack (63-bit generic) ============
set -- $(getj P4); run_part attack_P4 env CFG_TORUS=0 sage $ATK "$1" "$2" 8 3650 40

# ============ 3. P2 and P6 attacks ============
set -- $(getj P2); run_part attack_P2 env CFG_TORUS=0 sage $ATK "$1" "$2" 7 958  40
set -- $(getj P6); run_part attack_P6 env CFG_TORUS=0 sage $ATK "$1" "$2" 7 1707 40

# ============ 4. list builds ============
set -- $(getj P5); run_part list_P5 python3 -u $LB P5 "$1" "$2" "$3" "$4" special 19,503 31,1661
set -- $(getj P3); run_part list_P3 python3 -u $LB P3 "$1" "$2" "$3" "$4" special 19,503 31,1661
set -- $(getj P2); run_part list_P2 python3 -u $LB P2 "$1" "$2" "$3" "$4" generic 19,503 31,1661
set -- $(getj P6); run_part list_P6 python3 -u $LB P6 "$1" "$2" "$3" "$4" generic 19,503 31,1661
set -- $(getj P4); run_part list_P4 python3 -u $LB P4 "$1" "$2" "$3" "$4" generic 19,503 31,1661

# ============ 5. correctness P2-P6 (19,503 and each prime's attack params) ==
set -- $(getj P2); run_part correct_P2 python3 -u $CK P2 "$1" "$2" "$3" "$4" generic 19,503 7,958
set -- $(getj P5); run_part correct_P5 python3 -u $CK P5 "$1" "$2" "$3" "$4" special 19,503 7,1627
set -- $(getj P6); run_part correct_P6 python3 -u $CK P6 "$1" "$2" "$3" "$4" generic 19,503 7,1707
set -- $(getj P3); run_part correct_P3 python3 -u $CK P3 "$1" "$2" "$3" "$4" special 19,503 8,3514
set -- $(getj P4); run_part correct_P4 python3 -u $CK P4 "$1" "$2" "$3" "$4" generic 19,503 8,3650

# ============ 6. microbenchmarks and m-sweep (P3-P6) ============
set -- $(getj P3); run_part micro_P3 sh tools/microbench.sh P3 "$1" "$2" "$3" "$4" special
set -- $(getj P5); run_part micro_P5 sh tools/microbench.sh P5 "$1" "$2" "$3" "$4" special
set -- $(getj P4); run_part micro_P4 sh tools/microbench.sh P4 "$1" "$2" "$3" "$4" generic
set -- $(getj P6); run_part micro_P6 sh tools/microbench.sh P6 "$1" "$2" "$3" "$4" generic
set -- $(getj P5); run_part msweep_P5 sh tools/msweep.sh P5 "$1" "$2" "$3" "$4"
set -- $(getj P3); run_part msweep_P3 sh tools/msweep.sh P3 "$1" "$2" "$3" "$4"

# ============ 7. profiles P3 and P4 at (19,503) ============
set -- $(getj P3); run_part profile_P3 python3 -u $PF P3 "$1" "$2" "$3" "$4" special 19 503
set -- $(getj P4); run_part profile_P4 python3 -u $PF P4 "$1" "$2" "$3" "$4" generic 19 503

# ============ 8. P7 and P8 (48 bits) ============
# P7 = 7*2^45-1 (special: torus + chain, v3(p^2-1)=2);  P8 = 2^48-93 (generic).
# Both are one-chunk lazy; attack parameters B=6, X=547 / 559.
set -- $(getj P7); run_part attack_P7 sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 6 547 40 1
set -- $(getj P8); run_part attack_P8 sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 6 559 40 0
set -- $(getj P7); run_part list_P7   sh tools/list_with_lz.sh P7 "$1" "$2" "$3" "$4" special 19,503 31,1661

# ============ 9. P9-P12 (attacks only; B and X given, never recomputed) ====
# P9  = 57*2^44-1  (special)   P10 = 2^50-117 (generic)
# P11 = 231*2^46-1 (special)   P12 = 2^54-53  (generic)
set -- $(getj P2g); run_part attack_P2g sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 7 958  40 0
set -- $(getj P1);  run_part attack_P1  sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 7 1000 40 1
set -- $(getj P9);  run_part attack_P9  sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 6 691  40 1
set -- $(getj P10); run_part attack_P10 sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 6 704  40 0
set -- $(getj P11); run_part attack_P11 sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 7 1187 40 1
set -- $(getj P12); run_part attack_P12 sh tools/attack_with_lz.sh "$1" "$2" "$3" "$4" 7 1207 40 0

# ===== 10. list builds, min of 5 per cell, at (19,503) and (31,1661) =======
# FLINT at (31,1661) stays a single run.  LIST_WITH5=1 adds configuration 5 on
# the generic prime P6 so that TOR_CALLS shows the torus falling back to m=4.
set -- $(getj P1); run_part list5_P1 env RUNS=5 sh tools/list_with_lz.sh P1 "$1" "$2" "$3" "$4" special 19,503 31,1661
set -- $(getj P5); run_part list5_P5 env RUNS=5 sh tools/list_with_lz.sh P5 "$1" "$2" "$3" "$4" special 19,503 31,1661
set -- $(getj P7); run_part list5_P7 env RUNS=5 sh tools/list_with_lz.sh P7 "$1" "$2" "$3" "$4" special 19,503 31,1661
set -- $(getj P6); run_part list5_P6 env RUNS=5 LIST_WITH5=1 sh tools/list_with_lz.sh P6 "$1" "$2" "$3" "$4" generic 19,503 31,1661

# ===== 10b. list builds at each prime's own ATTACK parameters, min of 5 =====
# Same start curves and the same 8 configurations as the list5_* parts.  These
# lists are small, so FLINT gets all 5 runs too (the single-run exception in
# list_builds.py applies only at B=31).
set -- $(getj P7); run_part list5atk_P7 env RUNS=5 sh tools/list_with_lz.sh P7 "$1" "$2" "$3" "$4" special 6,547
set -- $(getj P1); run_part list5atk_P1 env RUNS=5 sh tools/list_with_lz.sh P1 "$1" "$2" "$3" "$4" special 7,1000
set -- $(getj P5); run_part list5atk_P5 env RUNS=5 sh tools/list_with_lz.sh P5 "$1" "$2" "$3" "$4" special 7,1627
set -- $(getj P6); run_part list5atk_P6 env RUNS=5 LIST_WITH5=1 sh tools/list_with_lz.sh P6 "$1" "$2" "$3" "$4" generic 7,1707

# ===== 11. repeated runs of configuration b only, 5 repetitions ===========
# Same 40 instances; no FLINT; Sage verification on the first repetition only.
set -- $(getj P1 ); run_part brep_P1  sage tools/c4_brep.sage "$1" "$2" 7 1000 40 5 1
set -- $(getj P2g); run_part brep_P2g sage tools/c4_brep.sage "$1" "$2" 7 958  40 5 0
set -- $(getj P5 ); run_part brep_P5  sage tools/c4_brep.sage "$1" "$2" 7 1627 40 5 1
set -- $(getj P6 ); run_part brep_P6  sage tools/c4_brep.sage "$1" "$2" 7 1707 40 5 0
set -- $(getj P7 ); run_part brep_P7  sage tools/c4_brep.sage "$1" "$2" 6 547  40 5 1
set -- $(getj P8 ); run_part brep_P8  sage tools/c4_brep.sage "$1" "$2" 6 559  40 5 0
set -- $(getj P9 ); run_part brep_P9  sage tools/c4_brep.sage "$1" "$2" 6 691  40 5 1
set -- $(getj P10); run_part brep_P10 sage tools/c4_brep.sage "$1" "$2" 6 704  40 5 0
set -- $(getj P11); run_part brep_P11 sage tools/c4_brep.sage "$1" "$2" 7 1187 40 5 1
set -- $(getj P12); run_part brep_P12 sage tools/c4_brep.sage "$1" "$2" 7 1207 40 5 0

echo "$(ts) ALL PARTS FINISHED"
echo "$(ts) results in ./results :"
ls -1 results | sed 's/^/    /'
