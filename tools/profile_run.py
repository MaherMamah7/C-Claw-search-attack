#!/usr/bin/env python3 -u
"""Share of list-building time in root-finding / specialization / rest,
plus per-l root-finding time. Wall and buckets measured in the same process.
usage: profile_run.py NAME p s ja jb special|generic B X"""
import subprocess, os, sys, time, re
NAME,p,s,ja,jb,kind,B,X = sys.argv[1:9]
final = ("6  torus+cf desc",{"CLAW_FLAT":"1","CLAW_TORUS":"1"}) if kind=="special" \
        else ("6g m=4+cf desc",{"CLAW_FLAT":"1"})
CFG=[("1  FLINT inc",{"CLAW_LORDER":"inc"}), final,
     ("2  FLINT desc",{}),
     (final[0].split()[0]+" inc", dict(final[1],CLAW_LORDER="inc"))]
def run(env,n=3):
    e=dict(os.environ); e.update(env); e["CLAW_RFSTATS"]="1"
    best=None
    for _ in range(n):
        t0=time.time(); r=subprocess.run(["./test_list_prof",p,s,ja,jb,B,X],env=e,capture_output=True)
        dt=time.time()-t0; err=r.stderr.decode()
        m=re.search(r"rootfind=([\d.]+) specialize=([\d.]+) rest=([\d.]+) claw=([\d.]+)",err)
        tot=re.search(r"total=(\d+)",err)
        per={}
        for k,v in re.findall(r"l(\d+)=([\d.]+)",err.split("[rfT]")[1] if "[rfT]" in err else ""):
            per[int(k)]=float(v)
        cnt=dict((int(k),int(v)) for k,v in re.findall(r"l(\d+)=(\d+)",err.split("[rf]")[1].split("\n")[0]))
        if best is None or dt<best[0]: best=(dt,[float(x) for x in m.groups()],int(tot.group(1)),per,cnt)
    return best
print(f"=== profile  {NAME}  p={p} s={s} ({kind})  (B,X)=({B},{X})  best of 3")
print(f"\n{'config':<18}{'wall':>9}{'rootfind':>10}{'special':>9}{'rest':>8}   {'rf%':>6}{'sp%':>6}{'rest%':>7}{'calls':>9}")
keep={}
for lab,env in CFG:
    w,(rf,sp,_,cl),n,per,cnt=run(env)
    rest=w-rf-sp-cl
    keep[lab]=(per,cnt,rf)
    print(f"{lab:<18}{w:>9.4f}{rf:>10.4f}{sp:>9.4f}{rest:>8.4f}   "
          f"{100*rf/w:>5.1f}%{100*sp/w:>5.1f}%{100*rest/w:>6.1f}%{n:>9}",flush=True)
print(f"\nper-l root-finding time (s) and call count:")
ls=sorted({l for lab in keep for l in keep[lab][1]})
print(f"{'config':<18}" + "".join(f"{('l='+str(l)):>14}" for l in ls))
for lab in keep:
    per,cnt,_=keep[lab]
    print(f"{lab:<18}" + "".join(f"{per.get(l,0):>8.4f}/{cnt.get(l,0):<5d}" for l in ls),flush=True)
