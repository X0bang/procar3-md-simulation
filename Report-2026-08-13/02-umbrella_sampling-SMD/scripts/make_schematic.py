#!/usr/bin/env python3
# Fig 0 — schematic of the initial (equilibrated) T1 model, the lateral pull
# direction, and the umbrella-window positions. Real coordinates.
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyArrow, FancyArrowPatch
from pathlib import Path
import MDAnalysis as mda

ROOT = Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
OUT  = ROOT.parent/"Report-2026-08-13"/"02-umbrella_sampling-SMD"/"images"
GRO  = ROOT/"01_equilibration"/"ref"/"T1"/"step7_relax_final.gro"
NDX  = ROOT/"03_umbrella_windows"/"T1"/"chain_index.ndx"
WDAT = ROOT/"03_umbrella_windows"/"T1"/"windows.dat"

avail={f.name for f in font_manager.fontManager.ttflist}
for fam in ["Arial","Liberation Sans","DejaVu Sans"]:
    if fam in avail: plt.rcParams["font.family"]=fam; break
plt.rcParams.update({"font.size":7,"axes.linewidth":0.5,"axes.labelsize":7,"axes.titlesize":7.5,"xtick.labelsize":6,"ytick.labelsize":6,"xtick.major.width":0.5,"ytick.major.width":0.5,"axes.spines.top":False,"axes.spines.right":False,"savefig.dpi":300,"figure.dpi":300,"pdf.fonttype":42})

def read_ndx(fn):
    g={}; cur=None
    for l in open(fn):
        l=l.strip()
        if l.startswith("["):
            cur=l.strip("[] ").strip(); g[cur]=[]
        elif l and cur is not None:
            g[cur]+= [int(x) for x in l.split()]
    return {k:np.array(v)-1 for k,v in g.items()}   # to 0-based

u=mda.Universe(str(GRO))
pos=u.atoms.positions/10.0   # nm
box=u.dimensions[:3]/10.0
ndx=read_ndx(NDX)
SOLU=ndx["SOLU"]
n=len(SOLU); t=n//3
A_full=SOLU[:t]; B_full=SOLU[t:2*t]; C_full=SOLU[2*t:]
chA=ndx["chAc"]; BC=ndx["BCc"]         # pull groups (helix cores)
# membrane phosphates
Pnames=np.array([a.name for a in u.atoms])
Pmask=(Pnames=="P")
Ppos=pos[Pmask]

comA_xy=pos[chA,:2].mean(0); comBC_xy=pos[BC,:2].mean(0)
d0=np.linalg.norm(comA_xy-comBC_xy)
u_dir=(comA_xy-comBC_xy)/d0                          # pull direction (A away from BC)

# window centers
cent=[float(l.split()[1]) for l in open(WDAT) if len(l.split())>=2]
cent=np.array(cent)

CA,CB,CC="#2878B5","#F8AC8C","#9AC9DB"
fig,(axS,axT)=plt.subplots(1,2,figsize=(13,6.2))

# ---------- Panel A: side view x-z ----------
axS.scatter(Ppos[:,0],Ppos[:,2],s=6,color="#b9c4cc",alpha=0.5,label="lipid phosphate")
for grp,c,lab in [(A_full,CA,"chain A"),(B_full,CB,"chain B"),(C_full,CC,"chain C")]:
    axS.scatter(pos[grp,0],pos[grp,2],s=4,color=c,alpha=0.55)
zlo,zhi=Ppos[:,2].min(),Ppos[:,2].max()
axS.axhspan(zlo,zhi,color="#eef1f3",zorder=0)
axS.text(box[0]*0.02,zhi-0.3,"lipid bilayer",fontsize=9,color="grey",va="top")
# horizontal arrow: pull is IN-PLANE (lateral), within the membrane
zmid=(zlo+zhi)/2
axS.add_patch(FancyArrowPatch((5.2,zmid),(9.2,zmid),arrowstyle="-|>",mutation_scale=20,lw=2.2,color="#C82423",zorder=6))
axS.text(7.0,zmid+0.35,"lateral pull (in-plane)",color="#C82423",fontsize=9,ha="center")
axS.set_xlabel("x (nm)"); axS.set_ylabel("z, bilayer normal (nm)")
axS.set_title("Side view",loc="left")
axS.set_xlim(0,box[0]); axS.set_aspect("equal")

# ---------- Panel B: top view x-y ----------
for grp,c,lab in [(A_full,CA,"chain A  (pulled)"),(B_full,CB,"chain B"),(C_full,CC,"chain C")]:
    axT.scatter(pos[grp,0],pos[grp,1],s=5,color=c,alpha=0.55,label=lab)
axT.scatter(*comA_xy,marker="X",s=90,color=CA,edgecolor="k",lw=0.6,zorder=6)
axT.scatter(*comBC_xy,marker="X",s=90,color="#7a5230",edgecolor="k",lw=0.6,zorder=6)
axT.annotate("A COM",comA_xy,textcoords="offset points",xytext=(-42,2),fontsize=9,color=CA)
axT.annotate("B+C COM = group BC",comBC_xy,textcoords="offset points",xytext=(-8,-16),fontsize=9,color="#7a5230")

# umbrella window ghost positions of chain A along the pull axis
rad=0.6
for i,cc in enumerate(cent):
    p=comBC_xy+cc*u_dir
    fc="#C82423" if False else "none"
    circ=Circle(p,rad,fill=False,ec="#2878B5",lw=1.0,alpha=0.55,zorder=3)
    axT.add_patch(circ)
# highlight native window and far window
axT.add_patch(Circle(comBC_xy+cent[0]*u_dir,rad,fill=True,fc=CA,ec="k",lw=0.5,alpha=0.30,zorder=2))
# pull arrow (offset to the side so it doesn't cover the window rings)
perp=np.array([-u_dir[1],u_dir[0]])
p_start=comA_xy+u_dir*0.4+perp*0.9
p_end=comBC_xy+u_dir*(cent[-1]+0.3)+perp*0.9
arr=FancyArrowPatch(p_start,p_end,arrowstyle="-|>",mutation_scale=22,lw=2.6,color="#C82423",zorder=7)
axT.add_patch(arr)

axT.set_xlabel("x (nm)"); axT.set_ylabel("y (nm)")
axT.set_title("Top view, looking down the bilayer normal",loc="left")
axT.set_aspect("equal")
allx=np.r_[pos[SOLU,0], (comBC_xy+cent[-1]*u_dir)[0]]
ally=np.r_[pos[SOLU,1], (comBC_xy+cent[-1]*u_dir)[1]]
x0,x1=min(allx)-1.4, max(allx)+1.6; y0,y1=min(ally)-1.4, max(ally)+1.8
axT.set_xlim(x0,x1); axT.set_ylim(y0,y1)

# labels placed in empty corners with connectors
# pull label -> upper-left, connect to arrow midpoint
midarr=0.5*(p_start+p_end)
axT.annotate("SMD pull direction\n= reaction coordinate\nA–BC lateral distance",
             xy=tuple(midarr),xytext=(x0+0.2,y1-0.3),ha="left",va="top",fontsize=9.5,color="#C82423",
             arrowprops=dict(arrowstyle="-",color="#C82423",lw=0.8,alpha=0.7))
# windows label -> lower-right, connect to a mid ring
midring=comBC_xy+cent[len(cent)//2]*u_dir
axT.annotate(f"{len(cent)} umbrella windows\nA COM harmonically\nrestrained at each blue ring",
             xy=tuple(midring),xytext=(x1-0.2,y0+0.2),ha="right",va="bottom",fontsize=9,color="#2878B5",
             arrowprops=dict(arrowstyle="-",color="#2878B5",lw=0.8,alpha=0.7))
# native / far distance markers (small, near the axis)
axT.text(*(comBC_xy+cent[0]*u_dir+perp*1.55-u_dir*0.35),f"native d0 = {d0:.2f} nm",fontsize=8.5,color="dimgrey",ha="center")
axT.text(*(comBC_xy+cent[-1]*u_dir+np.array([0.15,-0.25])),f"~{cent[-1]:.1f} nm",fontsize=8.5,color="dimgrey")
axT.legend(loc="lower left",fontsize=8,framealpha=0.9)

fig.suptitle("Model and umbrella windows",fontsize=13)
fig.tight_layout(rect=[0,0,1,0.96])
OUT.mkdir(parents=True,exist_ok=True)
fig.savefig(OUT/"fig0_schematic.png",bbox_inches="tight",dpi=120)
print("saved",OUT/"fig0_schematic.png")
print(f"d0={d0:.3f} nm, windows={len(cent)}, box={box[0]:.1f} x {box[1]:.1f} x {box[2]:.1f} nm")
