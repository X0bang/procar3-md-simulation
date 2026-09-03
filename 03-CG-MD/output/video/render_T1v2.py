import sys, os, numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import minimize_vectors, distance_array
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

PROD="/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD/04_production/T1_v2/rep03"
OUT="/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD/output/video/frames_T1v2"
CHAIN_C=["#1f4e79","#a01820","#c56a20"]   # A,B,C (deep, science tone)
CUT=0.65; NFRAMES=300
TEST = len(sys.argv)>1 and sys.argv[1]=="test"
for _f in ["Arial","Liberation Sans","DejaVu Sans"]:
    if any(_f==f.name for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"]=_f; break

u=mda.Universe(f"{PROD}/prod.tpr", f"{PROD}/prod.xtc")
frags=sorted([f for f in u.atoms.fragments if 20<len(f)<400], key=lambda f:-len(f))[:3]
frags=sorted(frags, key=lambda f:f.residues.resids.min())
BBs=[f.select_atoms("name BB") for f in frags]
water=u.select_atoms("resname W")
po4  =u.select_atoms("name PO4")
tail =u.select_atoms("resname POPC POPE POPS and name GL1 GL2 C1A C2A C3A C4A C1B C2B C3B C4B D2A")
rng=np.random.default_rng(0)
wsub=np.sort(rng.choice(len(water), size=min(4200,len(water)), replace=False))
tsub=np.sort(rng.choice(len(tail),  size=min(5200,len(tail)),  replace=False))

def disp_all(ts):
    box=ts.dimensions
    for f in frags: f.unwrap(compound='group', reference='com', inplace=True)
    coms=[b.center_of_mass() for b in BBs]; ref=coms[0]
    # anchor = imaged protein COM
    imaged=[ref + minimize_vectors(c-ref, box) for c in coms]
    anchor=np.mean(imaged, axis=0)
    prot=[(minimize_vectors(b.positions-anchor, box))/10 for b in BBs]  # nm
    wpos=(minimize_vectors(water.positions[wsub]-anchor, box))/10
    ppos=(minimize_vectors(po4.positions-anchor, box))/10
    tpos=(minimize_vectors(tail.positions[tsub]-anchor, box))/10
    return prot, wpos, ppos, tpos, box

frames=[0, len(u.trajectory)//2, len(u.trajectory)-1] if TEST else np.linspace(0,len(u.trajectory)-1,NFRAMES).astype(int)
R0,R1=8.2,5.6
def ease(x): return x*x*x*(x*(x*6-15)+10)

for n,i in enumerate(frames):
    u.trajectory[i]; prot,wpos,ppos,tpos,box=disp_all(u.trajectory.ts)
    mins=[distance_array(BBs[a].positions,BBs[b].positions,box=box).min()/10 for a in range(3) for b in range(a+1,3)]
    mind=min(mins); state="trimer" if sum(m<CUT for m in mins)>=2 else ("dimer" if any(m<CUT for m in mins) else "separated")
    fig=plt.figure(figsize=(7.0,7.0)); ax=fig.add_subplot(111,projection='3d')
    ax.set_facecolor("white")
    # water cloud (transparent, visible)
    ax.scatter(wpos[:,0],wpos[:,1],wpos[:,2],s=9,c="#7fb3de",alpha=0.10,edgecolors='none',depthshade=False)
    # membrane hydrophobic tails (transparent, fills bilayer thickness)
    ax.scatter(tpos[:,0],tpos[:,1],tpos[:,2],s=7,c="#e8c9a0",alpha=0.13,edgecolors='none',depthshade=False)
    # membrane PO4 headgroups (two leaflets)
    ax.scatter(ppos[:,0],ppos[:,1],ppos[:,2],s=15,c="#cf8a52",alpha=0.38,edgecolors='none',depthshade=False)
    # protein three chains (opaque, front)
    for k,c in enumerate(prot):
        ax.plot(c[:,0],c[:,1],c[:,2],'-',color=CHAIN_C[k],lw=2.4,alpha=0.98,solid_capstyle='round')
        ax.scatter(c[:,0],c[:,1],c[:,2],s=40,color=CHAIN_C[k],edgecolors='white',linewidths=.4,depthshade=True)
    R=R0+(R1-R0)*ease(n/max(1,len(frames)-1)) if not TEST else 8.2
    ax.set_xlim(-R,R); ax.set_ylim(-R,R); ax.set_zlim(-R,R)
    ax.view_init(elev=14, azim=-70+35*n/max(1,len(frames)-1))
    ax.set_box_aspect((1,1,1)); ax.set_axis_off()
    t_us=i*0.8/1000; t_max=(len(u.trajectory)-1)*0.8/1000
    # --- title ---
    fig.text(0.04,0.955,"proCAR T1_v2",fontsize=17,fontweight='bold',color="#1a1a1a")
    fig.text(0.04,0.915,f"t = {t_us:5.2f} µs   |   min inter-chain BB {mind:4.2f} nm",
             fontsize=9,color="#444",family='monospace')
    # --- three-state indicator (未接触/接触/组装) ---
    STATES=[("separated","Separated","#9aa0a6"),
            ("dimer","Contact","#e08a2e"),
            ("trimer","Assembled","#c0202a")]
    ar=fig.get_size_inches(); asp=ar[0]/ar[1]
    for si,(key,lab,scol) in enumerate(STATES):
        y=0.86-si*0.040; on=(state==key)
        rr=0.011 if on else 0.008
        fig.patches.append(plt.Circle((0.058,y),rr,transform=fig.transFigure,
                           facecolor=scol if on else "white",edgecolor=scol,
                           linewidth=1.3,zorder=6))
        fig.text(0.088,y,lab,fontsize=10.5 if on else 8.5,va='center',
                 color=scol if on else "#b0b0b0",fontweight='bold' if on else 'normal')
    # --- time progress bar (bottom) ---
    bx0,bx1,by,bh=0.04,0.96,0.045,0.016
    fig.patches.append(plt.Rectangle((bx0,by),bx1-bx0,bh,transform=fig.transFigure,
                       facecolor="#e6e6e6",edgecolor="none",zorder=4))
    frac=t_us/t_max if t_max>0 else 0
    barcol={"separated":"#9aa0a6","dimer":"#e08a2e","trimer":"#c0202a"}[state]
    fig.patches.append(plt.Rectangle((bx0,by),(bx1-bx0)*frac,bh,transform=fig.transFigure,
                       facecolor=barcol,edgecolor="none",zorder=5))
    fig.text(bx0,by+bh+0.008,"0 µs",fontsize=7,color="#888")
    fig.text(bx1,by+bh+0.008,f"{t_max:.0f} µs",fontsize=7,color="#888",ha='right')
    fig.subplots_adjust(0,0.09,1,1)
    tag="test_" if TEST else "frame_"
    fig.savefig(f"{OUT}/{tag}{n:04d}.png",dpi=125); plt.close(fig)
    if TEST or n%50==0: print(f"  {n}: t={t_us:.2f}us min={mind:.2f} {state} water={len(wpos)} po4={len(ppos)}")
print("done" if not TEST else "test done")
