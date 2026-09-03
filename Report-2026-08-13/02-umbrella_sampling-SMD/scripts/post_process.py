#!/usr/bin/env python3
# Post-process the gap-filled WHAM PMFs: apply 2D Jacobian correction G=W+kT*ln(r),
# extract contact-well depths at several cutoffs, rank T1-T4, compare to dgpred.
import numpy as np
from pathlib import Path
ROOT=Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
SYS=["T1","T2","T3","T4"]
kB=0.00831446; Tk=310.15; kT=kB*Tk           # 2.5787 kJ/mol
KCAL=1/4.184
# dgpred ΔG_insertion (kcal/mol), from integrated_analysis/infile/dgpred_results.csv
DGINS={"T1":-3.277,"T2":-2.103,"T3":-5.006,"T4":-5.867}
CUTS=[1.5,2.0]

def load(T):
    a=[[float(x) for x in l.split()] for l in open(ROOT/f"04_wham/{T}/v2/pmf.xvg") if l[0] not in "#@" and len(l.split())>=2]
    a=np.array(a); return a[:,0],a[:,1]

print(f"{'sys':4} {'rmin':>6} | " + " ".join(f"depth<{c}nm(kcal)".rjust(16) for c in CUTS) + f" {'full(kcal)':>11}")
res={}
for T in SYS:
    r,W=load(T)
    G=W+kT*np.log(r)            # 2D Jacobian correction
    G=G-G.min()
    rmin=r[np.argmin(W+kT*np.log(r))]
    row=[]
    for c in CUTS:
        m=r<=c
        row.append((G[m].max()-0.0)*KCAL if m.any() else np.nan)
    full=(G.max())*KCAL
    res[T]=(row,full,rmin)
    print(f"{T:4} {rmin:6.2f} | " + " ".join(f"{v:16.1f}" for v in row) + f" {full:11.1f}")

print("\n=== 相对排序 (Jacobian-corrected contact-well depth, deepest=strongest) ===")
for i,c in enumerate(CUTS):
    rank=sorted(SYS,key=lambda T:res[T][0][i],reverse=True)
    print(f"  depth<{c}nm: " + " > ".join(f"{T}({res[T][0][i]:.1f})" for T in rank))
rankf=sorted(SYS,key=lambda T:res[T][1],reverse=True)
print(f"  full-pull : " + " > ".join(f"{T}({res[T][1]:.1f})" for T in rankf))

print("\n=== 与 dgpred ΔG_insertion 对照 (kcal/mol) ===")
print(f"{'sys':4} {'assembly<2.0nm':>15} {'ΔG_insert(dgpred)':>18}")
for T in SYS:
    print(f"{T:4} {res[T][0][1]:15.1f} {DGINS[T]:18.2f}")
print("\n  注: assembly 深度为相对量(尾部未平台化,绝对值不可报);ΔG_insert 越负=越易插膜。")
