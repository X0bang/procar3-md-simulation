import sys, numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, minimize_vectors
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
PALETTE=["#2878B5","#C82423"]
SOLU={"T3":1050,"T1":912}
def roll(y,w=25):
    y=np.asarray(y,float)
    if len(y)<3: return y
    k=min(w,len(y)); c=np.convolve(y,np.ones(k)/k,mode="same"); return c
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
res={}
for i,V in enumerate(["T3","T1"]):
    try:
        u=mda.Universe(f"{V}/prod.tpr",f"{V}/prod.xtc")
    except Exception as e:
        print(V,"load fail",e); continue
    n=SOLU[V]; half=n//2
    A=u.atoms[:half]; B=u.atoms[half:n]
    t=[]; comd=[]; mind=[]
    for ts in u.trajectory:
        box=ts.dimensions
        ca=A.center_of_mass(); cb=B.center_of_mass()
        d=np.linalg.norm(minimize_vectors(cb-ca,box))
        m=distance_array(A.positions,B.positions,box=box).min()
        t.append(ts.time/1000.0); comd.append(d/10.0); mind.append(m/10.0)  # nm
    t=np.array(t); comd=np.array(comd); mind=np.array(mind)
    res[V]=(t,comd,mind)
    ax[0].plot(t,comd,color=PALETTE[i],alpha=0.3,lw=0.8)
    ax[0].plot(t,roll(comd),color=PALETTE[i],lw=2,label=f"{V} (n={len(t)}f, last {comd[-1]:.2f} nm)")
    ax[1].plot(t,mind,color=PALETTE[i],alpha=0.3,lw=0.8)
    ax[1].plot(t,roll(mind),color=PALETTE[i],lw=2,label=f"{V}")
    print(f"{V}: {len(t)} frames, t={t[-1]:.1f} ns | COM {comd[0]:.2f}->{comd[-1]:.2f} nm (max {comd.max():.2f}) | min {mind[0]:.2f}->{mind[-1]:.2f} nm")
ax[0].set_title("AB centroid distance"); ax[0].set_xlabel("Time (ns)"); ax[0].set_ylabel("Centroid distance (nm)"); ax[0].legend(fontsize=8)
ax[1].set_title("AB minimum atom distance"); ax[1].set_xlabel("Time (ns)"); ax[1].set_ylabel("Min distance (nm)"); ax[1].legend(fontsize=8)
for a in ax: a.grid(alpha=0.3)
plt.tight_layout(); plt.savefig("AB_dimer_atomistic_T3_vs_T1.png",dpi=150)
print("saved AB_dimer_atomistic_T3_vs_T1.png")
