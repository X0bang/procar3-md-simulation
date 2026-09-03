import sys, os, numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import minimize_vectors, distance_array
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

PROD="/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD/04_production/T2/rep03"
OUT="/vast/projects/callab_procar_boyue/proCAR3_v1/animation-plans/assembly_T2/frames"
CHAIN_C=["#2878B5","#C82423","#F8AC8C"]  # A blue, B red, C orange
CUT=0.65
NFRAMES=300
for _f in ["Arial","Liberation Sans","DejaVu Sans"]:
    if any(_f==f.name for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"]=_f; break

u=mda.Universe(f"{PROD}/prod.tpr", f"{PROD}/prod.xtc")
frags=sorted([f for f in u.atoms.fragments if 20<len(f)<400], key=lambda f:-len(f))[:3]
frags=sorted(frags, key=lambda f:f.residues.resids.min())
BBs=[f.select_atoms("name BB") for f in frags]

nfr=len(u.trajectory)
idxs=np.linspace(0,nfr-1,NFRAMES).astype(int)

def image(ts):
    box=ts.dimensions
    for f in frags: f.unwrap(compound='group', reference='com', inplace=True)
    coms=[b.center_of_mass() for b in BBs]; ref=coms[0]
    out=[]
    for b,com in zip(BBs,coms):
        d=minimize_vectors(com-ref, box)
        out.append(b.positions - com + (ref+d))
    allc=np.vstack(out)
    center=np.array([allc[:,0].mean(), allc[:,1].mean(), allc[:,2].mean()])
    return [(c-center)/10 for c in out]  # center xy&z, A->nm

# camera zoom: ease-in-out from wide (separated) to tight (assembled)
R0, R1 = 7.6, 3.7
def ease(x):  # smootherstep
    return x*x*x*(x*(x*6-15)+10)

for n,i in enumerate(idxs):
    u.trajectory[i]; cs=image(u.trajectory.ts)
    box=u.trajectory.ts.dimensions
    mins=[distance_array(BBs[a].positions,BBs[b].positions,box=box).min()/10
          for a in range(3) for b in range(a+1,3)]
    mind=min(mins); state="trimer" if sum(m<CUT for m in mins)>=2 else ("dimer" if any(m<CUT for m in mins) else "separated")
    fig=plt.figure(figsize=(6.4,6.4)); ax=fig.add_subplot(111,projection='3d')
    for k,c in enumerate(cs):
        ax.plot(c[:,0],c[:,1],c[:,2],'-',color=CHAIN_C[k],lw=2.2,alpha=.85,solid_capstyle='round')
        ax.scatter(c[:,0],c[:,1],c[:,2],s=34,color=CHAIN_C[k],edgecolors='white',linewidths=.35,depthshade=True)
    R = R0 + (R1-R0)*ease(n/(NFRAMES-1))
    ax.set_xlim(-R,R); ax.set_ylim(-R,R); ax.set_zlim(-R,R)
    ax.view_init(elev=17, azim=-60 + 40*n/NFRAMES)  # slow rotate 40 deg
    ax.set_box_aspect((1,1,1)); ax.set_axis_off()
    t_us=i*0.8/1000
    ax.text2D(0.05,0.95,f"T2 CG-MD self-assembly", transform=ax.transAxes, fontsize=13, fontweight='bold')
    ax.text2D(0.05,0.90,f"t = {t_us:5.2f} µs", transform=ax.transAxes, fontsize=11, family='monospace')
    col={"separated":"#888","dimer":"#F8AC8C","trimer":"#C82423"}[state]
    ax.text2D(0.05,0.855,f"min inter-chain {mind:4.2f} nm   [{state}]", transform=ax.transAxes, fontsize=10, color=col)
    fig.subplots_adjust(0,0,1,1)
    fig.savefig(f"{OUT}/frame_{n:04d}.png",dpi=120); plt.close(fig)
    if n%50==0: print(f"  {n}/{NFRAMES}  t={t_us:.2f}us min={mind:.2f} {state}")
print(f"done: {NFRAMES} frames, axis +-{R:.1f} nm")
