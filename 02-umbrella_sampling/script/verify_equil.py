#!/usr/bin/env python3
# 平衡核验:对 01_equilibration/TN 的 relax 轨迹算三项指标,判断能否作 SMD 起点。
#   1) 盒子横向面积(Box-X*Y)收敛 —— 稀疏化脂质是否弛豫到位
#   2) 三聚体 CA-RMSD 走平 —— 蛋白从初始建模构象是否沉降稳定
#   3) A<->BC 膜内(xy)质心距离 —— 三聚体有没有解离/漂开
# 用 md_env 的 python3 跑。图存 05_analysis/equil_verification/,数值打印到 stdout。
import glob, os, numpy as np
from pathlib import Path
import MDAnalysis as mda
from MDAnalysis.analysis import rms
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")

PROJECT_ROOT = _find_project_root(Path(__file__).resolve().parent)
BASE = str(PROJECT_ROOT / "02-umbrella_sampling")
OUT  = f"{BASE}/05_analysis/equil_verification"; os.makedirs(OUT, exist_ok=True)
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
SYSTEMS = ["T1", "T2", "T3", "T4"]

def read_solu(ndx_path):
    grp, cur = {}, None
    for ln in open(ndx_path):
        ln = ln.strip()
        if ln.startswith("["): cur = ln.strip("[] ").strip(); grp[cur] = []
        elif ln and cur: grp[cur] += [int(x) for x in ln.split()]
    return grp["SOLU"]

def conv(x, t, win_ns=10):
    """末段 win_ns 的均值±std,以及与前一段 win_ns 的漂移量"""
    x = np.asarray(x); t = np.asarray(t)
    last = x[t >= t[-1]-win_ns]; prev = x[(t < t[-1]-win_ns) & (t >= t[-1]-2*win_ns)]
    drift = abs(np.mean(last) - np.mean(prev)) if len(prev) else float("nan")
    return np.mean(last), np.std(last), drift

data = {}
for T in SYSTEMS:
    d = f"{BASE}/01_equilibration/{T}"
    tpr, xtc = f"{d}/step7_relax.tpr", f"{d}/relax_fixed.xtc"   # 由 verify_equil.sh 预先去PBC
    ndx = glob.glob(f"{BASE}/00_charmm_gui/{T}-charmm-gui-*/gromacs/index.ndx")[0]
    try:
        u = mda.Universe(tpr, xtc)
        solu = read_solu(ndx)
        prot = u.atoms[[i-1 for i in solu]]   # 轨迹已 -pbc mol -center,蛋白已整体化居中
        n = prot.n_atoms; c = n//3
        A, BC = prot[:c], prot[c:]
        ca = prot.select_atoms("name CA")
        ca0 = None
        t, area, dist, rmsd = [], [], [], []
        for ts in u.trajectory:
            t.append(u.trajectory.time/1000.0)                       # ns
            area.append(ts.dimensions[0]*ts.dimensions[1]/100.0)      # nm^2
            dxy = np.linalg.norm((A.center_of_mass()-BC.center_of_mass())[:2])/10.0
            dist.append(dxy)                                          # nm
            pos = ca.positions.copy()
            if ca0 is None: ca0 = pos
            rmsd.append(rms.rmsd(pos, ca0, superposition=True)/10.0)  # nm
        data[T] = dict(t=np.array(t), area=np.array(area), dist=np.array(dist), rmsd=np.array(rmsd),
                       natoms=n, cachain=ca.n_atoms//3)
        print(f"[{T}] frames={len(t)} 时长={t[-1]:.1f}ns  蛋白原子={n} (每链{n//3})  CA/链={ca.n_atoms//3}")
    except Exception as e:
        print(f"[{T}] 失败: {e}")

# ---- 数值汇总表 ----
print("\n================ 平衡核验汇总(末10ns 均值±std / 与前10ns漂移)================")
print(f"{'体系':<4}{'盒面积 nm²':>20}{'三聚体RMSD nm':>22}{'A↔BC膜内距 nm':>24}")
for T in SYSTEMS:
    if T not in data: print(f"{T:<4}  (无数据)"); continue
    m = data[T]
    am,asd,adr = conv(m["area"], m["t"]); rm,rsd,rdr = conv(m["rmsd"], m["t"]); dm,dsd,ddr = conv(m["dist"], m["t"])
    print(f"{T:<4}{am:>8.1f}±{asd:<3.1f}(Δ{adr:.1f}){rm:>10.3f}±{rsd:<.3f}(Δ{rdr:.3f}){dm:>11.3f}±{dsd:<.3f}(Δ{ddr:.3f})")
print("  解读: Δ(末10ns vs 前10ns 漂移)越小=越收敛; A↔BC 距应稳在~0.5-0.9nm 不放大(否则在解离)")

# ---- 出图: 3面板 ----
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
titles = [("Box lateral area", "Area (nm$^2$)", "area"),
          ("Trimer CA-RMSD (vs t=0)", "RMSD (nm)", "rmsd"),
          ("Chain A <-> BC in-plane COM distance", "Distance (nm)", "dist")]
for k,(title,ylab,key) in enumerate(titles):
    for i,T in enumerate(SYSTEMS):
        if T not in data: continue
        m = data[T]
        ax[k].plot(m["t"], m[key], color=PALETTE[i], lw=1.4, label=T)
    ax[k].set_title(title); ax[k].set_xlabel("Time (ns)"); ax[k].set_ylabel(ylab)
    ax[k].legend(frameon=False, fontsize=9)
plt.tight_layout()
png = f"{OUT}/equil_verification.png"; plt.savefig(png, dpi=140)
print(f"\n图已保存: {png}")
