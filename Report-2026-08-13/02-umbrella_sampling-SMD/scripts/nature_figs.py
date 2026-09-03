#!/usr/bin/env python3
# Nature-spec figures for Report-2026-08-13. Uses gap-filled v2 PMFs + Jacobian.
# Output: PNG(300dpi)+PDF, single col 89mm / double col 183mm, sans 6-7pt, no top/right spine.
import numpy as np, glob, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path

ROOT=Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
OUT=ROOT.parent/"Report-2026-08-13"/"02-umbrella_sampling-SMD"/"images"; OUT.mkdir(parents=True,exist_ok=True)
SYS=["T1","T2","T3","T4"]
PAL=dict(zip(SYS,["#2878B5","#9AC9DB","#F8AC8C","#C82423"]))
MK=dict(zip(SYS,["o","s","^","D"]))
kT=0.00831446*310.15; KCAL=1/4.184
MM=1/25.4; COL1=89*MM; COL2=183*MM        # column widths (inches)

avail={f.name for f in font_manager.fontManager.ttflist}
sans=next((f for f in ["Arial","Helvetica","Liberation Sans","DejaVu Sans"] if f in avail),"DejaVu Sans")
plt.rcParams.update({
 "font.family":"sans-serif","font.sans-serif":[sans],"font.size":7,
 "axes.linewidth":0.5,"axes.labelsize":7,"axes.titlesize":7.5,
 "xtick.labelsize":6,"ytick.labelsize":6,
 "xtick.major.width":0.5,"ytick.major.width":0.5,"xtick.major.size":2.2,"ytick.major.size":2.2,
 "legend.fontsize":6,"legend.frameon":False,"lines.linewidth":1.0,
 "axes.spines.top":False,"axes.spines.right":False,
 "figure.dpi":300,"savefig.dpi":300,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})

def save(fig,name):
    for ext in ("png","pdf"): fig.savefig(OUT/f"{name}.{ext}",bbox_inches="tight",pad_inches=0.02)
    plt.close(fig); print("  saved",name)

def load_xy(fn):
    a=[[float(p.split()[0]),float(p.split()[1])] for p in open(fn) if p[0] not in "#@" and len(p.split())>=2]
    return np.array(a)
def pmf_corr(T):                          # Jacobian-corrected, min=0
    d=load_xy(ROOT/f"04_wham/{T}/v2/pmf.xvg"); r=d[:,0]; G=d[:,1]+kT*np.log(r); return r,G-G.min()
def roll(y,w=50):
    return np.convolve(y,np.ones(w)/w,mode="same") if len(y)>=w else y

# window means/hists (for figs 4,5)
BINS=np.arange(0.4,3.2,0.01)
def win_data(T):
    out=[]
    for dd in sorted(d for d in glob.glob(str(ROOT/f"03_umbrella_windows/{T}/win[0-9]*")) if Path(d).is_dir()):
        f=Path(dd)/"pullx.xvg"
        if not f.exists(): continue
        a=[float(l.split()[1]) for l in open(f) if l[0] not in "#@" and len(l.split())>=2 and float(l.split()[0])>=5000]
        if len(a)<1000: continue
        a=np.array(a); h,_=np.histogram(a,bins=BINS,density=True)
        out.append((int(re.search(r"win(\d+)$",dd).group(1)),a.mean(),a.std(),h))
    return sorted(out,key=lambda x:x[1])

# depths
DEP={}
for T in SYS:
    r,G=pmf_corr(T)
    DEP[T]={c:(G[r<=c].max() if (r<=c).any() else np.nan)*KCAL for c in (1.5,2.0)}
    DEP[T]["full"]=G.max()*KCAL; DEP[T]["rmin"]=r[np.argmin(load_xy(ROOT/f'04_wham/{T}/v2/pmf.xvg')[:,1]+kT*np.log(r))]
EXPR={"T1":8.1,"T2":3.1,"T3":13.9,"T4":6.0}; DGINS={"T1":-3.28,"T2":-2.10,"T3":-5.01,"T4":-5.87}
SMDpk={"T1":717,"T2":1001,"T3":642,"T4":524}

# ---------- Fig 1: SMD force ----------
fig,ax=plt.subplots(2,2,figsize=(COL2,COL2*0.62),sharex=True)
for a,T in zip(ax.ravel(),SYS):
    px=load_xy(ROOT/f"02_smd/{T}/pullx.xvg"); pf=load_xy(ROOT/f"02_smd/{T}/pullf.xvg")
    n=min(len(px),len(pf)); x=px[:n,1]; f=pf[:n,1]
    a.plot(x,f,color=PAL[T],alpha=0.25,lw=0.4); a.plot(x,roll(f),color=PAL[T],lw=1.0)
    a.axhline(f.max(),color="0.5",ls=":",lw=0.5)
    a.set_title(T,loc="right",color=PAL[T],fontweight="bold")
    a.annotate(f"peak {f.max():.0f}",(x[np.argmax(f)],f.max()),xytext=(3,-8),textcoords="offset points",fontsize=5.5)
for a in ax[-1]: a.set_xlabel("A–BC lateral distance (nm)")
for a in ax[:,0]: a.set_ylabel("Pull force (kJ mol$^{-1}$ nm$^{-1}$)")
fig.suptitle("SMD pull force",fontsize=8); fig.tight_layout(rect=[0,0,1,0.97]); save(fig,"fig1_smd_force")

# ---------- Fig 2: gap-filled Jacobian-corrected PMF ----------
fig,ax=plt.subplots(figsize=(COL1*1.5,COL1*1.05))
for T in SYS:
    r,G=pmf_corr(T); ax.plot(r,G*KCAL,color=PAL[T],lw=1.2,label=f"{T} ({DEP[T]['full']:.0f})")
ax.axvspan(2.5,5.1,color="0.9",zorder=0)
ax.text(2.6,ax.get_ylim()[1]*0.9,"tail: not\nplateaued",fontsize=5.5,color="0.4")
ax.set_xlabel("A–BC lateral distance (nm)"); ax.set_ylabel("PMF, Jacobian-corr. (kcal mol$^{-1}$)")
ax.legend(title="full depth (kcal)",title_fontsize=6,ncol=2); ax.set_title("Assembly PMF"); fig.tight_layout(); save(fig,"fig2_pmf_full")

# ---------- Fig 3: ranking migration (cumulative depth vs cutoff) ----------
cuts=[1.5,2.0,2.5,3.0,None]; labs=["1.5","2.0","2.5","3.0","full"]
fig,ax=plt.subplots(figsize=(COL1*1.5,COL1*1.05))
for T in SYS:
    r,G=pmf_corr(T); ys=[(G[r<=c].max() if c else G.max())*KCAL for c in cuts]
    ax.plot(range(len(cuts)),ys,marker=MK[T],color=PAL[T],lw=1.0,ms=3.5,label=T)
ax.set_xticks(range(len(cuts))); ax.set_xticklabels(labs)
ax.set_xlabel("cutoff (nm)"); ax.set_ylabel("cumulative depth (kcal mol$^{-1}$)"); ax.legend(ncol=4)
ax.set_title("Depth ranking"); fig.tight_layout(); save(fig,"fig3_ranking_migration")

# ---------- Fig 4: final window landings + T1 irreducible barrier ----------
fig,ax=plt.subplots(figsize=(COL2,COL1*0.75))
for j,T in enumerate(SYS):
    y=len(SYS)-j; W=win_data(T); means=[w[1] for w in W if w[1]<2.6]
    ax.scatter(means,[y]*len(means),color=PAL[T],s=6,zorder=3)
    ax.text(0.5,y,T,ha="right",va="center",color=PAL[T],fontweight="bold",fontsize=7)
# annotate T1 irreducible gap (~0.86-0.92)
ax.annotate("T1 bistable barrier\n(irreducible, 0.86–0.92 nm)",(0.89,4),xytext=(1.35,4.35),
            fontsize=5.5,color="#C82423",arrowprops=dict(arrowstyle="->",color="#C82423",lw=0.6))
ax.set_yticks([]); ax.set_xlim(0.45,2.65); ax.set_ylim(0.4,4.7)
ax.set_xlabel("A–BC lateral distance = window landing (nm)")
ax.set_title("Window coverage",loc="left")
fig.tight_layout(); save(fig,"fig4_window_coverage")

# ---------- Fig 5: adjacent-window overlap (final v2) ----------
fig,ax=plt.subplots(2,2,figsize=(COL2,COL2*0.6),sharey=True)
for a,T in zip(ax.ravel(),SYS):
    W=[w for w in win_data(T) if w[1]<2.4]; mids=[]; ov=[]
    for i in range(len(W)-1):
        o=np.minimum(W[i][3],W[i+1][3]).sum()*0.01; mids.append(0.5*(W[i][1]+W[i+1][1])); ov.append(o)
    mids=np.array(mids); ov=np.array(ov)
    a.plot(mids,ov,color=PAL[T],lw=0.8); a.scatter(mids,ov,color=PAL[T],s=4)
    a.axhline(0.10,color="0.5",ls=":",lw=0.5)
    bad=ov<0.10; a.scatter(mids[bad],ov[bad],color="#C82423",marker="x",s=14,lw=0.8,zorder=5)
    a.set_title(f"{T}: {bad.sum()} gaps",loc="right",color=PAL[T],fontweight="bold")
for a in ax[-1]: a.set_xlabel("adjacent-window midpoint (nm)")
for a in ax[:,0]: a.set_ylabel("histogram overlap")
fig.suptitle("Window overlap",fontsize=8); fig.tight_layout(rect=[0,0,1,0.96]); save(fig,"fig5_overlap_gaps")

# ---------- Fig 6: 5-round gap-fill campaign (k escalation) ----------
rounds=["orig","r1","r2","r3","r4","r5"]; kvals=[1000,5000,"8k/10k",12000,12000,30000]
addT1=[29,5,5,2,3,6]; addT2=[28,4,2,2,2,6]
fig,ax=plt.subplots(figsize=(COL1*1.6,COL1))
x=np.arange(len(rounds))
ax.bar(x-0.2,addT1,0.4,color=PAL["T1"],label="T1 windows added")
ax.bar(x+0.2,addT2,0.4,color=PAL["T2"],label="T2 windows added")
for i,k in enumerate(kvals): ax.text(i,max(addT1[i],addT2[i])+0.6,f"k={k}",ha="center",fontsize=4.5,color="0.4",rotation=0)
ax.set_xticks(x); ax.set_xticklabels(rounds); ax.set_ylabel("windows"); ax.set_ylim(0,32)
ax.set_title("Gap-fill campaign",loc="left"); ax.legend()
fig.tight_layout(); save(fig,"fig6_gapfill_campaign")

# ---------- Fig 7: magnitude vs literature ----------
fig,ax=plt.subplots(figsize=(COL1*1.5,COL1*1.05))
x=np.arange(4); w=0.36
ax.bar(x-w/2,[DEP[T][1.5] for T in SYS],w,color="#9AC9DB",label="contact <1.5 nm")
ax.bar(x+w/2,[DEP[T]["full"] for T in SYS],w,color="#2878B5",label="full pull")
ax.axhspan(4,12,color="#C82423",alpha=0.15); ax.axhline(5.7,color="#C82423",ls="--",lw=0.8)
ax.text(3.4,6.6,"GpA exp. −5.7",fontsize=5,color="#C82423",ha="right")
ax.text(3.4,12.6,"literature 4–12",fontsize=5,color="#C82423",ha="right")
ax.set_xticks(x); ax.set_xticklabels(SYS); ax.set_ylabel("assembly ΔG magnitude (kcal mol$^{-1}$)"); ax.legend()
ax.set_title("Depth vs literature"); fig.tight_layout(); save(fig,"fig7_magnitude_check")

# ---------- Fig 8: assembly vs insertion vs expression (inverted-U) ----------
fig,ax=plt.subplots(1,2,figsize=(COL2,COL1*0.95))
# (a) inverted-U: expression vs assembly strength, ordered by assembly
order=sorted(SYS,key=lambda T:DEP[T][2.0])
xs=[DEP[T][2.0] for T in order]; ys=[EXPR[T] for T in order]
ax[0].plot(xs,ys,"-",color="0.6",lw=0.8,zorder=1)
for T in SYS: ax[0].scatter(DEP[T][2.0],EXPR[T],color=PAL[T],s=22,zorder=3); ax[0].annotate(T,(DEP[T][2.0],EXPR[T]),xytext=(3,3),textcoords="offset points",fontsize=6,color=PAL[T],fontweight="bold")
ax[0].set_xlabel("assembly strength <2.0 nm (kcal mol$^{-1}$)"); ax[0].set_ylabel("surface expression (%)")
ax[0].set_title("Inverted-U",loc="left")
# (b) three metrics side by side (ranks)
metrics={"assembly\n(<2.0)":[DEP[T][2.0] for T in SYS],"insertion ease\n(−dgpred)":[-DGINS[T] for T in SYS],"expression\n(%)":[EXPR[T] for T in SYS]}
xm=np.arange(3)
for k,T in enumerate(SYS):
    vals=[metrics[m][k] for m in metrics]
    # normalize each metric to 0-1 for comparability
    norm=[]
    for mi,m in enumerate(metrics):
        col=metrics[m]; norm.append((col[k]-min(col))/(max(col)-min(col)))
    ax[1].plot(xm,norm,marker=MK[T],color=PAL[T],lw=1.0,ms=3.5,label=T)
ax[1].set_xticks(xm); ax[1].set_xticklabels(list(metrics.keys())); ax[1].set_ylabel("normalised (0–1)")
ax[1].set_title("Normalised metrics",loc="left")
h,l=ax[1].get_legend_handles_labels(); fig.legend(h,l,ncol=4,loc="lower center",bbox_to_anchor=(0.5,-0.02),fontsize=6)
fig.suptitle("Assembly vs expression",fontsize=8); fig.tight_layout(rect=[0,0,1,0.95]); save(fig,"fig8_assembly_expression")

print("\nDEPTHS(kcal):")
for T in SYS: print(f"  {T}: <1.5={DEP[T][1.5]:.1f} <2.0={DEP[T][2.0]:.1f} full={DEP[T]['full']:.1f} rmin={DEP[T]['rmin']:.2f}")
