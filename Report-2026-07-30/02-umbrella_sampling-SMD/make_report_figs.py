#!/usr/bin/env python3
# Report figures for the 2026-07-30 stage report. All from real data.
import numpy as np, glob, re, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path

ROOT = Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
OUT  = ROOT.parent/"Report-2026-07-30"/"02-umbrella_sampling-SMD"/"images"
OUT.mkdir(parents=True, exist_ok=True)
SYS  = ["T1", "T2", "T3", "T4"]
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423"]     # T1..T4
COL = dict(zip(SYS, PALETTE))
KCAL = 1/4.184

# font: fall back to an installed sans (real Arial absent on cluster)
avail = {f.name for f in font_manager.fontManager.ttflist}
for fam in ["Arial", "Liberation Sans", "DejaVu Sans"]:
    if fam in avail:
        plt.rcParams["font.family"] = fam; break
plt.rcParams["axes.titlesize"]=12; plt.rcParams["figure.dpi"]=110

def load_xy(fn):
    a=[]
    for l in open(fn):
        if not l or l[0] in "#@": continue
        p=l.split()
        if len(p)>=2:
            try: a.append([float(p[0]),float(p[1])])
            except ValueError: pass
    return np.array(a)

def roll(y,w=50):
    if len(y)<w: return y
    k=np.ones(w)/w
    return np.convolve(y,k,mode="same")

def win_dirs(T):
    ds=sorted(d for d in glob.glob(str(ROOT/f"03_umbrella_windows/{T}/win[0-9]*")) if Path(d).is_dir())
    return [(int(re.search(r"win(\d+)$",d).group(1)),d) for d in ds]

def win_mean(pxf):
    a=[float(l.split()[1]) for l in open(pxf) if l[0] not in "#@" and len(l.split())>=2 and float(l.split()[0])>=5000]
    a=np.array(a); return (a.mean(),a.std(),a) if len(a) else (np.nan,np.nan,a)

def centers(T):
    d={}
    for l in open(ROOT/f"03_umbrella_windows/{T}/windows.dat"):
        p=l.split()
        if len(p)>=2: d[int(p[0])]=float(p[1])
    return d

# ---------- precompute window means / histograms ----------
BINS=np.arange(0.4,3.2,0.01);
WIN={}   # T -> list of (idx, target, mean, std, hist)
for T in SYS:
    rows=[]
    for idx,d in win_dirs(T):
        pxf=Path(d)/"pullx.xvg"
        if not pxf.exists(): continue
        m,s,a=win_mean(pxf)
        if np.isnan(m): continue
        h,_=np.histogram(a,bins=BINS,density=True)
        rows.append((idx,centers(T).get(idx,np.nan),m,s,h))
    WIN[T]=rows

# =========================================================
# FIG 1 — SMD force vs lateral distance (2x2)
# =========================================================
fig,axes=plt.subplots(2,2,figsize=(11,7.5),sharex=True)
peaks={}
for ax,T in zip(axes.ravel(),SYS):
    px=load_xy(ROOT/f"02_smd/{T}/pullx.xvg"); pf=load_xy(ROOT/f"02_smd/{T}/pullf.xvg")
    n=min(len(px),len(pf)); x=px[:n,1]; f=pf[:n,1]
    pk=f.max(); peaks[T]=pk; xpk=x[np.argmax(f)]
    ax.plot(x,f,color=COL[T],alpha=0.3,lw=0.8)
    ax.plot(x,roll(f),color=COL[T],lw=2)
    ax.axhline(pk,color="grey",ls=":",lw=1)
    ax.annotate(f"peak {pk:.0f} kJ/mol/nm\n@ {xpk:.2f} nm\nstart {x[0]:.2f} nm",(xpk,pk),
                textcoords="offset points",xytext=(8,-4),fontsize=9,color="k")
    ax.set_title(T,loc="right")
    ax.grid(alpha=0.25)
for ax in axes[-1]: ax.set_xlabel("A–BC lateral COM distance (nm)")
for ax in axes[:,0]: ax.set_ylabel("Pull force (kJ/mol/nm)")
fig.suptitle("Fig 1  SMD pull force vs lateral distance",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.97]); fig.savefig(OUT/"fig1_smd_force.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 2 — Full-pull PMF overlay
# =========================================================
fig,ax=plt.subplots(figsize=(9,6))
depths={}
for T in SYS:
    p=load_xy(ROOT/f"04_wham/{T}/pmf.xvg"); r=p[:,0]; g=p[:,1]-p[:,1].min()
    depths[T]=g.max()
    ax.plot(r,g,color=COL[T],lw=2.2,label=f"{T}: depth {g.max():.0f} kJ/mol ({g.max()*KCAL:.0f} kcal/mol)")
ax.axvspan(2.5,5.1,color="grey",alpha=0.12)
ax.text(2.55,ax.get_ylim()[1]*0.92,"tail: never plateaus\n(unconverged)",fontsize=9,color="dimgrey")
ax.set_xlabel("A–BC lateral COM distance (nm)"); ax.set_ylabel("PMF (kJ/mol, min=0)")
ax.set_title("Fig 2  Full-pull WHAM PMF")
ax.legend(); ax.grid(alpha=0.25)
fig.tight_layout(); fig.savefig(OUT/"fig2_pmf_full.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 3 — Ranking migration: cumulative depth vs cutoff
# =========================================================
cuts=[1.5,2.0,2.5,3.0,None]; labels=["<1.5","<2.0","<2.5","<3.0","full"]
D={T:[] for T in SYS}
for T in SYS:
    p=load_xy(ROOT/f"04_wham/{T}/pmf.xvg"); r=p[:,0]; g=p[:,1]; gmin=g.min()
    for c in cuts:
        if c is None: D[T].append(g.max()-gmin)
        else:
            m=r<=c; D[T].append((g[m].max()-gmin) if m.any() else np.nan)
fig,ax=plt.subplots(figsize=(9,6))
xx=np.arange(len(labels))
for T in SYS:
    ax.plot(xx,D[T],"-o",color=COL[T],lw=2,label=T)
ax.set_xticks(xx); ax.set_xticklabels([f"{l}\nnm" if l!="full" else "full\npull" for l in labels])
ax.set_ylabel("Cumulative PMF depth  G(cut) − G(min)  (kJ/mol)")
ax.set_title("Fig 3  Depth ranking migrates with cutoff")
ax.legend(); ax.grid(alpha=0.25)
# annotate rankings
for i,l in enumerate(labels):
    rank=" > ".join(sorted(SYS,key=lambda T:D[T][i],reverse=True))
    ax.annotate(rank,(i,-14),ha="center",fontsize=7.5,color="dimgrey",annotation_clip=False)
ax.set_ylim(bottom=-22); ax.set_xlim(-0.45,4.45)
fig.tight_layout(); fig.savefig(OUT/"fig3_ranking_migration.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 4 — Window drift: target vs actual equilibrated mean
# =========================================================
fig,ax=plt.subplots(figsize=(8,7.5))
for T in SYS:
    tgt=[w[1] for w in WIN[T] if not np.isnan(w[1])]
    act=[w[2] for w in WIN[T] if not np.isnan(w[1])]
    ax.scatter(tgt,act,color=COL[T],s=28,alpha=0.8,label=T,edgecolor="none")
lim=[0.6,5.1]; ax.plot(lim,lim,"k--",lw=1,label="no drift (y=x)")
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("Intended window center (nm)"); ax.set_ylabel("Actual equilibrated mean (nm)")
ax.set_title("Fig 4  Window drift off restraint centers")
ax.annotate("points BELOW line =\nwindow slid inward\ntoward the contact basin",(1.6,0.9),fontsize=9,color="dimgrey")
ax.legend(loc="lower right"); ax.grid(alpha=0.25)
fig.tight_layout(); fig.savefig(OUT/"fig4_window_drift.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 5 — Adjacent-window overlap vs distance + gaps
# =========================================================
fig,axes=plt.subplots(2,2,figsize=(11,7.5),sharey=True)
for ax,T in zip(axes.ravel(),SYS):
    w=sorted([x for x in WIN[T]],key=lambda z:z[2])
    mids=[]; ov=[]
    for i in range(len(w)-1):
        if w[i][2]>=2.4: break
        o=np.minimum(w[i][4],w[i+1][4]).sum()*0.01
        mids.append(0.5*(w[i][2]+w[i+1][2])); ov.append(o)
    mids=np.array(mids); ov=np.array(ov)
    ax.plot(mids,ov,"-o",color=COL[T],ms=4,lw=1.5)
    ax.axhline(0.10,color="grey",ls=":",lw=1)
    bad=ov<0.10
    ax.scatter(mids[bad],ov[bad],color="#C82423",s=70,zorder=5,marker="x")
    ax.set_title(f"{T}: {bad.sum()} gaps below 0.10")
    ax.grid(alpha=0.25)
for ax in axes[-1]: ax.set_xlabel("Adjacent-window midpoint distance (nm)")
for ax in axes[:,0]: ax.set_ylabel("Histogram overlap coeff.")
axes[0,0].text(0.62,0.11,"overlap = 0.10 gate",fontsize=8,color="grey")
fig.suptitle("Fig 5  Adjacent-window histogram overlap",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.97]); fig.savefig(OUT/"fig5_overlap_gaps.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 6 — Gap-fill plan: existing vs proposed new windows
# =========================================================
NEW={"T1":[0.89,0.96,1.04,1.11,1.35],
     "T2":[1.13,1.21,1.56,1.63],
     "T3":[1.15,1.21,1.27,1.65,1.71],
     "T4":[1.72,2.37,2.44]}
fig,ax=plt.subplots(figsize=(10,4.6))
for j,T in enumerate(SYS):
    y=len(SYS)-j
    ex=[w[2] for w in WIN[T] if w[2]<2.6]
    ax.scatter(ex,[y]*len(ex),color=COL[T],s=30,label=f"{T} existing")
    ax.scatter(NEW[T],[y]*len(NEW[T]),color="#C82423",marker="*",s=170,edgecolor="k",lw=0.4,zorder=5)
    ax.text(0.55,y,T,va="center",ha="right",fontsize=11,color=COL[T],fontweight="bold")
    ax.text(2.68,y,f"+{len(NEW[T])}",va="center",fontsize=10,color="#C82423")
ax.set_yticks([]); ax.set_xlim(0.5,2.85); ax.set_ylim(0.4,4.7)
ax.set_xlabel("A–BC lateral COM distance (nm)")
ax.scatter([],[],color="grey",s=30,label="existing windows (actual mean)")
ax.scatter([],[],color="#C82423",marker="*",s=170,edgecolor="k",lw=0.4,label="proposed new windows (k=5000)")
ax.set_title("Fig 6  Gap-fill plan, 17 new windows")
ax.legend(loc="upper right",fontsize=8); ax.grid(alpha=0.2,axis="x")
fig.tight_layout(); fig.savefig(OUT/"fig6_fill_plan.png",bbox_inches="tight"); plt.close(fig)

# =========================================================
# FIG 7 — Magnitude reality check vs literature
# =========================================================
contact={T:(D[T][0]*KCAL) for T in SYS}   # <1.5 nm depth in kcal/mol
full={T:(depths[T]*KCAL) for T in SYS}
fig,ax=plt.subplots(figsize=(9,6))
x=np.arange(len(SYS)); w=0.36
ax.bar(x-w/2,[contact[T] for T in SYS],w,color="#9AC9DB",label="This work: contact region (<1.5 nm)")
ax.bar(x+w/2,[full[T] for T in SYS],w,color="#2878B5",label="This work: full pull")
ax.axhspan(4,12,color="#C82423",alpha=0.18)
ax.axhline(5.7,color="#C82423",lw=1.5,ls="--")
ax.text(3.15,6.4,"GpA experiment −5.7\nkcal/mol",color="#C82423",fontsize=9,ha="right")
ax.text(3.15,10.3,"literature TM-helix\nassociation ≈ 4–12 kcal/mol",color="#C82423",fontsize=9,ha="right")
ax.set_xticks(x); ax.set_xticklabels(SYS)
ax.set_ylabel("Association free-energy magnitude (kcal/mol)")
ax.set_title("Fig 7  Depth vs literature association free energy")
ax.legend(loc="upper left"); ax.grid(alpha=0.25,axis="y")
fig.tight_layout(); fig.savefig(OUT/"fig7_magnitude_check.png",bbox_inches="tight"); plt.close(fig)

print("Saved figures to", OUT)
for f in sorted(OUT.glob("*.png")): print("  ", f.name, f.stat().st_size//1024, "KB")
# also dump the numbers used, for the doc
print("\nPeaks:",{k:round(v) for k,v in peaks.items()})
print("Full depths kJ:",{k:round(v) for k,v in depths.items()})
print("Contact<1.5 kcal:",{k:round(contact[k],1) for k in SYS})
print("Full kcal:",{k:round(full[k],1) for k in SYS})
