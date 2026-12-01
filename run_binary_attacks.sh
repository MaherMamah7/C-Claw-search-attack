#!/bin/sh
# Configuration 3b attacks (binary splitting + our arithmetic, increasing
# order), on the same 40 instances as the main batch.  RUN AFTER run_batch.sh.
#
#     caffeinate -i nohup ./run_binary_attacks.sh > binary_attacks.log 2>&1 &
#
# Optionally restrict to some primes:
#     caffeinate -i nohup ./run_binary_attacks.sh binattack_P3 > binary_attacks.log 2>&1 &
#     caffeinate -i nohup ./run_binary_attacks.sh 'binattack_P[34]' > binary_attacks.log 2>&1 &
#
# Each part writes results/binattack_<prime>.txt and is skipped if that file
# already ends with its "=== END <part> ===" marker, so this can be stopped
# and restarted without losing finished work.
cd "$(dirname "$0")" || exit 1
mkdir -p results

ts(){ date "+%Y-%m-%d %H:%M:%S"; }

WANT="$*"
want_part(){
  [ -z "$WANT" ] && return 0
  for w in $WANT; do case "$1" in $w) return 0;; esac; done
  return 1
}

# Refuse to run alongside any other measurement process, including a
# run_batch.sh that is merely between parts (no child running at that instant).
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
    busy="$busy run_batch.sh($q)"
  done
  if [ -n "$busy" ]; then
    echo "$(ts) ABORT: another measurement process is already running:$busy"
    echo "$(ts) wait for run_batch.sh to finish, then restart this script"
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

# Check before building: never relink a binary that a running batch is using.
busy_check
echo "$(ts) building"
make claw >/dev/null 2>&1 || { echo "$(ts) BUILD FAILED"; exit 1; }
echo "$(ts) build ok"

ATKB=tools/c4_attack_binary.sage
N=40

# prime  p  s  B  X  N  torus(1=special -> config b uses the torus, 0=generic -> m=4)
# Each part runs configuration 3b AND configuration b on every instance in the
# same session; configuration a is taken from results/attack_*.txt.
run_part binattack_P1 sage $ATKB 5805421394657279    13 7 1000 $N 1
run_part binattack_P2 sage $ATKB 4503599627370551     7 7 958  $N 0
run_part binattack_P5 sage $ATKB 108086391056891903   5 7 1627 $N 1
run_part binattack_P6 sage $ATKB 144115188075855859   2 7 1707 $N 0
run_part binattack_P7 sage $ATKB 246290604621823      3 6 547  $N 1
run_part binattack_P8 sage $ATKB 281474976710563      2 6 559  $N 0

run_part binattack_P2g sage $ATKB 4503599627370323     2 7 958  $N 0
run_part binattack_P9  sage $ATKB 1002754604531711    11 6 691  $N 1
run_part binattack_P10 sage $ATKB 1125899906842507     2 6 704  $N 0
run_part binattack_P11 sage $ATKB 16255179905040383    5 7 1187 $N 1
run_part binattack_P12 sage $ATKB 18014398509481931    2 7 1207 $N 0
echo "$(ts) ALL BINARY ATTACKS FINISHED"
ls -1 results | grep binattack | sed 's/^/    results\//'
