#!/bin/sh
# Print the lazy-reduction state (LAZY_OK, LZ_K) and the root-finder self-test
# result for one prime.  usage: lzinfo.sh p s
P=$1; S=$2
t=$(mktemp)
CLAW_LZSTATS=1 ./test_rootmont "$P" "$S" >"$t.out" 2>"$t.err"
grep '^\[lz\]' "$t.err" | sed 's/^/  /'
grep '^RESULT' "$t.out" | sed 's/^/  test_rootmont: /'
rm -f "$t" "$t.out" "$t.err"
