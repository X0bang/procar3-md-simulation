#!/usr/bin/env python3
# Prep for the PyMOL 3D render: extract T1 protein with chain IDs A/B/C,
# and dump arrow + umbrella-window coordinates (Angstrom) for the .pml script.
import numpy as np
from pathlib import Path
import MDAnalysis as mda

ROOT=Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
SP=Path("/tmp/claude-6757/-vast-projects-callab-procar-boyue-proCAR3-v1-02-umbrella-sampling/b12d9aa3-1a81-4a7c-9245-5df5796e3227/scratchpad")
GRO=ROOT/"01_equilibration"/"ref"/"T1"/"step7_relax_final.gro"
NDX=ROOT/"03_umbrella_windows"/"T1"/"chain_index.ndx"
WDAT=ROOT/"03_umbrella_windows"/"T1"/"windows.dat"

def read_ndx(fn):
    g={}; cur=None
    for l in open(fn):
        l=l.strip()
        if l.startswith("["): cur=l.strip("[] ").strip(); g[cur]=[]
        elif l and cur is not None: g[cur]+=[int(x) for x in l.split()]
    return {k:np.array(v)-1 for k,v in g.items()}

u=mda.Universe(str(GRO))
ndx=read_ndx(NDX); SOLU=ndx["SOLU"]; t=len(SOLU)//3
A_full,B_full,C_full=SOLU[:t],SOLU[t:2*t],SOLU[2*t:]
chA,BC=ndx["chAc"],ndx["BCc"]

# assign chain IDs on the protein and write a protein-only PDB (Angstrom)
u.add_TopologyAttr("chainIDs")
cid=np.array(u.atoms.chainIDs,dtype=object)
cid[A_full]="A"; cid[B_full]="B"; cid[C_full]="C"
u.atoms.chainIDs=cid
u.atoms[SOLU].write(str(SP/"protein_T1.pdb"))

P=u.atoms.positions  # Angstrom
comA=P[chA].mean(0); comBC=P[BC].mean(0)
udir=comA[:2]-comBC[:2]; udir=udir/np.linalg.norm(udir)
Pmask=np.array([a.name for a in u.atoms])=="P"; Pz=P[Pmask][:,2]
zmid=float((Pz.min()+Pz.max())/2)
cent=np.array([float(l.split()[1]) for l in open(WDAT) if len(l.split())>=2])*10.0  # nm->A

with open(SP/"coords.txt","w") as f:
    f.write(f"comA {comA[0]:.3f} {comA[1]:.3f} {comA[2]:.3f}\n")
    f.write(f"comBC {comBC[0]:.3f} {comBC[1]:.3f} {comBC[2]:.3f}\n")
    f.write(f"udir {udir[0]:.5f} {udir[1]:.5f}\n")
    f.write(f"zmid {zmid:.3f}\n")
    for c in cent:
        x=comBC[0]+c*udir[0]; y=comBC[1]+c*udir[1]
        f.write(f"win {x:.3f} {y:.3f} {zmid:.3f}\n")
print("wrote protein_T1.pdb and coords.txt; windows:",len(cent),"zmid(A):",round(zmid,1))
