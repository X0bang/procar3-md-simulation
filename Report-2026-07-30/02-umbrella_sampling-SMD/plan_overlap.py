#!/usr/bin/env python3
"""Authoritative gap analysis: per-window histogram from post-5ns pullx samples,
sort by ACTUAL mean, compute overlap between actually-adjacent windows,
propose fills where overlap < OVL_MIN. Overlap = sum_bins min(area-normalized)."""
import numpy as np, glob, re
from pathlib import Path

ROOT = Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
SYS = ["T1", "T2", "T3", "T4"]
WELL_MAX = 2.35      # well-region anchor; beyond = broken tail (out of scope)
OVL_MIN  = 0.10      # adjacent-window overlap below this = must fill
BINS = np.arange(0.4, 3.0, 0.01)   # 0.01 nm bins
BC = 0.5*(BINS[:-1]+BINS[1:])

def load(pxf):
    a=[]
    for l in open(pxf):
        if l[0] in "#@": continue
        p=l.split()
        if len(p)>=2 and float(p[0])>=5000: a.append(float(p[1]))
    return np.array(a)

def hist(a):
    h,_=np.histogram(a,bins=BINS,density=True)
    return h

for T in SYS:
    dirs=sorted(d for d in glob.glob(str(ROOT/f"03_umbrella_windows/{T}/win[0-9]*")) if Path(d).is_dir())
    W=[]
    for d in dirs:
        pxf=Path(d)/"pullx.xvg"
        if not pxf.exists(): continue
        a=load(pxf)
        if len(a)<1000: continue
        W.append((int(re.search(r"win(\d+)$",d).group(1)), a.mean(), a.std(), hist(a)))
    W.sort(key=lambda x:x[1])              # sort by actual mean
    n_exist=len(dirs)
    print(f"\n{'='*72}\n{T}: {n_exist} windows. Adjacent-in-mean overlaps (well region <{WELL_MAX}):")
    fills=[]
    for i in range(len(W)-1):
        m0,m1=W[i][1],W[i+1][1]
        if m0>=WELL_MAX: break
        ovl=np.minimum(W[i][3],W[i+1][3]).sum()*0.01
        flag = "  << FILL" if ovl<OVL_MIN else ""
        print(f"   win{W[i][0]:02d}({m0:.2f}) - win{W[i+1][0]:02d}({m1:.2f})  ovl={ovl:.3f}{flag}")
        if ovl<OVL_MIN:
            # number of new rungs so each sub-gap <= ~0.075 nm
            n=max(int(np.ceil((m1-m0)/0.078))-1,1)
            pts=[round(m0+(m1-m0)*(k+1)/(n+1),2) for k in range(n)]
            fills.append((m0,m1,ovl,pts))
    tot=sum(len(f[3]) for f in fills)
    print(f"  --- {T}: fill {len(fills)} gaps, {tot} new windows (start at win{n_exist:02d}) ---")
    allpts=[]
    for m0,m1,ovl,pts in fills:
        print(f"     gap {m0:.2f}->{m1:.2f} ovl={ovl:.3f}: add {pts}")
        allpts+=pts
    print(f"  ==> {T} NEW CENTERS: {allpts}")
