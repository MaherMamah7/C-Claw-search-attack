#!/bin/sh
# Header ([lz], test_rootmont, |L|) followed by the C4 attack.
# usage: attack_with_lz.sh p s ja jb B X N torus(0|1)
P=$1; S=$2; JA=$3; JB=$4; B=$5; X=$6; N=$7; TOR=$8
sh tools/lzinfo.sh "$P" "$S"
if [ "$TOR" = "1" ]; then
  LL=$(CLAW_FLAT=1 CLAW_TORUS=1 ./test_list "$P" "$S" "$JA" "$JB" "$B" "$X" | head -1)
else
  LL=$(CLAW_FLAT=1 ./test_list "$P" "$S" "$JA" "$JB" "$B" "$X" | head -1)
fi
echo "  list size at the start curve: $LL   (B=$B X=$X; |L| depends only on B,X)"
CFG_TORUS=$TOR sage tools/c4_attack.sage "$P" "$S" "$B" "$X" "$N"
