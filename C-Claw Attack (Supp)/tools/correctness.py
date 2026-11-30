#!/usr/bin/env python3 -u
"""test_rootmont + list identity vs the FLINT path, every backend x both orders.
usage: correctness.py NAME p s ja jb special|generic B,X [B,X ...]"""
import subprocess, os, sys, hashlib
NAME,p,s,ja,jb,kind = sys.argv[1:7]
BX=[tuple(a.split(',')) for a in sys.argv[7:]]
BACK=[("binary",   {"CLAW_FLAT":"1","CLAW_BINARY":"1","CLAW_CLOSED":"0"}),
      ("m=4",      {"CLAW_FLAT":"1","CLAW_CLOSED":"0"}),
      ("m=4+cf",   {"CLAW_FLAT":"1"})]
if kind=="special":
    BACK += [("torus",{"CLAW_FLAT":"1","CLAW_TORUS":"1","CLAW_CLOSED":"0"}),
             ("torus+cf",{"CLAW_FLAT":"1","CLAW_TORUS":"1"})]
print(f"=== correctness  {NAME}  p={p} s={s}  ({kind})")
r=subprocess.run(["./test_rootmont",p,s],capture_output=True)
tail=[l for l in r.stdout.decode().splitlines() if l.startswith("RESULT")]
print(f"  test_rootmont: {tail[0] if tail else 'NO RESULT LINE'}")
fallbacks=0; npass=0; nfail=0
def h_of(env,B,X):
    global fallbacks
    e=dict(os.environ); e.update(env); e["CLAW_CFSTATS"]="1"
    r=subprocess.run(["./test_list",p,s,ja,jb,B,X],env=e,capture_output=True)
    out=r.stdout.decode().splitlines()
    for tok in r.stderr.decode().replace("|"," ").split():
        if tok.startswith("fallback="): fallbacks+=int(tok.split("=")[1])
    return hashlib.md5("\n".join(sorted(out[1:])).encode()).hexdigest(), out[0]
print(f"\n{'(B,X)':<12}{'order':<6}{'backend':<12}{'|L|':>10}{'vs FLINT':>11}")
for B,X in BX:
    for order,oe in (("desc",{}),("inc",{"CLAW_LORDER":"inc"})):
        ref,L = h_of(dict(oe),B,X)                      # FLINT path
        print(f"{('('+B+','+X+')'):<12}{order:<6}{'FLINT':<12}{L.split('=')[1]:>10}{'reference':>11}",flush=True)
        for lab,env in BACK:
            e=dict(env); e.update(oe)
            h,L2 = h_of(e,B,X)
            ok = (h==ref and L2==L)
            npass += ok; nfail += (not ok)
            print(f"{'':<12}{order:<6}{lab:<12}{L2.split('=')[1]:>10}{('yes' if ok else 'NO'):>11}",flush=True)
print(f"\n  identity checks passed {npass}, failed {nfail}")
print(f"  total closed-form fallbacks over these runs: {fallbacks}")
if nfail:
    sys.exit(f"{nfail} correctness checks failed")
