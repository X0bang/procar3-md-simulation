#!/usr/bin/env python3
# T3 SMD 牵拉过程动画:BC 二聚体固定,链 A 在膜内被拉离。输出 GIF。
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib import font_manager
import MDAnalysis as mda
from MDAnalysis import transformations as trans
from pathlib import Path

ROOT=Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
OUT=ROOT.parent/"Report-2026-08-13"/"02-umbrella_sampling-SMD"/"images"/"T3_pull.gif"
av={f.name for f in font_manager.fontManager.ttflist}
plt.rcParams["font.sans-serif"]=[next((f for f in ["Arial","Liberation Sans","DejaVu Sans"] if f in av),"DejaVu Sans")]
CA_,CB_,CC_="#2878B5","#F8AC8C","#9AC9DB"

u=mda.Universe(str(ROOT/"02_smd/T3/smd.tpr"), str(ROOT/"02_smd/T3/smd.xtc"))
prot=u.select_atoms("protein")
u.trajectory.add_transformations(trans.unwrap(prot))    # 保持链完整
ca=prot.select_atoms("name CA"); nca=ca.n_atoms; t=nca//3
iA=np.arange(0,t); iB=np.arange(t,2*t); iC=np.arange(2*t,3*t)   # 三条链 CA

STEP=6                                    # 801->~134 帧
frames=[]
for ts in u.trajectory[::STEP]:
    p=ca.positions/10.0                    # nm
    bc=p[np.r_[iB,iC]].mean(0)             # BC 质心
    q=p-bc                                 # BC 居中
    frames.append((q.copy(), ts.time/1000.0))
print("frames:",len(frames))

# 用第 0/末帧定拉伸方向,旋转 xy 使拉伸沿 +x(便于横向展示)
A0=frames[0][0][iA].mean(0); Aend=frames[-1][0][iA].mean(0)
d=Aend[:2]-A0[:2]; ang=np.arctan2(d[1],d[0])
c,s=np.cos(-ang),np.sin(-ang); Rz=np.array([[c,-s,0],[s,c,0],[0,0,1]])
frames=[(q@Rz.T, tt) for q,tt in frames]

allz=np.concatenate([q[:,2] for q,_ in frames]); zlo,zhi=np.percentile(allz,2),np.percentile(allz,98)
allx=np.concatenate([q[:,0] for q,_ in frames]); ally=np.concatenate([q[:,1] for q,_ in frames])
xlo,xhi=allx.min()-0.5,allx.max()+0.5; ylo,yhi=ally.min()-0.5,ally.max()+0.5

fig=plt.figure(figsize=(7,4.2)); ax=fig.add_subplot(111,projection="3d")
def plane(z,ax):
    v=[[xlo,ylo,z],[xhi,ylo,z],[xhi,yhi,z],[xlo,yhi,z]]
    pc=Poly3DCollection([v],alpha=0.10,facecolor="#8090a0"); ax.add_collection3d(pc)

def draw(i):
    ax.clear()
    q,tt=frames[i]
    plane(zlo,ax); plane(zhi,ax)
    for idx,c,lab in [(iB,CB_,"B"),(iC,CC_,"C"),(iA,CA_,"A (pulled)")]:
        pts=q[idx]
        ax.plot(pts[:,0],pts[:,1],pts[:,2],"-o",color=c,ms=3,lw=2,label=lab)
    dist=np.linalg.norm(q[iA].mean(0)[:2]-q[np.r_[iB,iC]].mean(0)[:2])
    ax.set_xlim(xlo,xhi); ax.set_ylim(ylo,yhi); ax.set_zlim(zlo-1,zhi+1)
    ax.set_xlabel("pull axis (nm)",fontsize=8); ax.set_zlabel("membrane normal (nm)",fontsize=8)
    ax.set_yticklabels([]); ax.set_title(f"T3 SMD pull   t={tt:.1f} ns   A–BC = {dist:.2f} nm",fontsize=10)
    ax.view_init(elev=10,azim=-88)
    try: ax.set_box_aspect((xhi-xlo,yhi-ylo,(zhi-zlo)*1.4))
    except Exception: pass
    if i==0: ax.legend(loc="upper right",fontsize=8)
    return []

anim=FuncAnimation(fig,draw,frames=len(frames),blit=False)
anim.save(str(OUT),writer=PillowWriter(fps=18),dpi=110)
print("saved",OUT)
