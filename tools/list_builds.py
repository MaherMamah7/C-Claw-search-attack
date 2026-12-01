#!/usr/bin/env python3 -u
"""List-building time: min of RUNS runs per cell (FLINT at (31,1661) stays a
single run).  Prints every individual time, |L|, the root-finding count, and
the torus counters (TOR_CALLS and the two fallback counts).
  usage: list_builds.py NAME p s ja jb special|generic  B1,X1 [B2,X2 ...]
  env:   RUNS=5          runs per cell (default 3)
         LIST_WITH5=1    add configuration 5 on a generic prime, where the
                         torus is not applicable, so the fallback is visible"""
import subprocess, os, sys, time, hashlib, re
NAME,p,s,ja,jb,kind = sys.argv[1:7]
BX=[tuple(a.split(',')) for a in sys.argv[7:]]
RUNS=int(os.environ.get("RUNS","3"))
BAD=[]
C1  = ("1  FLINT inc",     {"CLAW_LORDER":"inc"})
C2  = ("2  FLINT desc",    {})
C3B = ("3b binary inc",    {"CLAW_FLAT":"1","CLAW_BINARY":"1","CLAW_CLOSED":"0","CLAW_LORDER":"inc"})
C3  = ("3  m=4 inc",       {"CLAW_FLAT":"1","CLAW_CLOSED":"0","CLAW_LORDER":"inc"})
C4  = ("4  m=4 desc",      {"CLAW_FLAT":"1","CLAW_CLOSED":"0"})
C5  = ("5  torus desc",    {"CLAW_FLAT":"1","CLAW_TORUS":"1","CLAW_CLOSED":"0"})
C6  = ("6  torus+cf desc", {"CLAW_FLAT":"1","CLAW_TORUS":"1"})
C7  = ("7  torus+cf inc",  {"CLAW_FLAT":"1","CLAW_TORUS":"1","CLAW_LORDER":"inc"})
C6G = ("6g m=4+cf desc",   {"CLAW_FLAT":"1"})
C7G = ("7g m=4+cf inc",    {"CLAW_FLAT":"1","CLAW_LORDER":"inc"})
if kind=="special":
    CFG=[C1,C2,C3B,C3,C4,C5,C6,C7]
else:
    CFG=[C1,C2,C3B,C3,C4]+([C5] if os.environ.get("LIST_WITH5")=="1" else [])+[C6G,C7G]
def run(env,B,X,n):
    e=dict(os.environ); e.update(env); e["CLAW_RFSTATS"]="1"; e["CLAW_COUNT"]="1"
    ts=[]; L=None; h=None; rf=0; tor=(0,0,0)
    for _ in range(n):
        t0=time.time()
        r=subprocess.run(["./test_list",p,s,ja,jb,B,X],env=e,capture_output=True)
        ts.append(time.time()-t0)
        out=r.stdout.decode().splitlines(); err=r.stderr.decode()
        L=out[0]; h=hashlib.md5("\n".join(sorted(out[1:])).encode()).hexdigest()
        m=re.search(r"total=(\d+)",err)
        if m: rf=int(m.group(1))
        m=re.search(r"TOR_CALLS=(\d+) fb_deep\(level>D\)=(\d+) fb_cretry=(\d+)",err)
        if m: tor=tuple(int(x) for x in m.groups())
    return ts,L,h,rf,tor
print(f"=== list builds  {NAME}  p={p} s={s}  ({kind})")
print(f"    start j = ({ja}, {jb})")
print(f"    min of {RUNS} runs per cell; single run for FLINT at (31,1661)")
for B,X in BX:
    print(f"\n-- (B,X)=({B},{X}) --",flush=True)
    res={}
    for lab,env in CFG:
        n = 1 if (lab.startswith(("1 ","2 ")) and B=="31") else RUNS
        res[lab]=run(env,B,X,n)
    ref=res["2  FLINT desc"][2]
    t1=min(res["1  FLINT inc"][0])
    w=8*RUNS
    print(f"{'config':<20}{'all runs (s)':<{w}}{'min':>9}{'|L|':>10}{'rootfinds':>11}"
          f"{'TOR_CALLS':>11}{'fb_deep':>8}{'fb_cret':>8}{'vs cfg1':>9}{'ident':>7}")
    for lab,_ in CFG:
        ts,L,h,rf,tor=res[lab]
        allt="".join(f"{t:7.3f} " for t in ts)
        print(f"{lab:<20}{allt:<{w}}{min(ts):>9.3f}{L.split('=')[1]:>10}{rf:>11}"
              f"{tor[0]:>11}{tor[1]:>8}{tor[2]:>8}{t1/min(ts):>8.1f}x"
              f"{('yes' if h==ref else 'NO'):>7}",flush=True)
        if h!=ref: BAD.append((B,X,lab))
if BAD:
    sys.exit(f"lists differ from the FLINT reference: {BAD}")
