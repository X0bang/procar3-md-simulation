#!/usr/bin/env python3
"""从 v1 的伞形采样轨迹计算逐窗诊断量,缓存到 data/。

产出三个文件:
    data/perwin_T2.npy   11 个窗口 × {膜抬升, 局部/远场厚度, 埋深, 倾角, 水计数, 酰基接触}
    data/decay.npy       膜形变的横向衰减剖面(win0 与 win25)
    data/setup_T2.npz    平衡后构象的坐标,供 fig00 使用

⚠️ 两条关键约定,改动前先读:

1. **一切与深度相关的量都必须用局部参考,不能用全局磷平面。**
   膜在螺旋附近整体抬起约 1.1 nm,用全局中平面数水会数到头基区的水,
   造成 16 倍的高估("跨膜水孔"就是这么来的伪影,已撤回)。
   本脚本对水计数同时输出全局(wg)和局部(wl)两版,fig06 就是对比这两者。

2. **局部 = 螺旋核心质心横向 15 Å 内;远场 = 32 Å 外。**
   衰减长度实测 λ ≈ 1.5–1.7 nm,盒子横向半宽 4.93 nm,所以远场取 32 Å 是合理的。

运行:
    cd <04-umbrella_sampling-single-helix>
    ~/.conda/envs/md_env/bin/python3 <REPORT>/scripts/compute_diagnostics.py
"""
import os, sys, warnings
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
from scipy.interpolate import griddata

warnings.filterwarnings("ignore")

REPORT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{REPORT}/data"
os.makedirs(OUT, exist_ok=True)

WINS = [0, 2, 5, 8, 10, 12, 15, 18, 20, 22, 25]
NFRAME = 12          # 每窗取末 N 帧
CORE = "resid 7-24"  # T2 的螺旋核心


def local_midplane(Pu, Pl, xy, box, n=13):
    """逐位置的局部中平面 z。网格插值上下叶磷面,再取到每个查询点。"""
    gx, gy = np.meshgrid(np.linspace(0, box[0], n), np.linspace(0, box[1], n))
    zu = griddata(Pu[:, :2], Pu[:, 2], (gx, gy), method="nearest")
    zl = griddata(Pl[:, :2], Pl[:, 2], (gx, gy), method="nearest")
    mu = griddata((gx.ravel(), gy.ravel()), zu.ravel(), xy, method="nearest")
    ml = griddata((gx.ravel(), gy.ravel()), zl.ravel(), xy, method="nearest")
    return 0.5 * (mu + ml)


def per_window():
    rows = []
    for w in WINS:
        d = f"03_umbrella_windows/T2/win{w}"
        if not os.path.exists(f"{d}/umbrella.xtc"):
            continue
        u = mda.Universe(f"{d}/umbrella.tpr", f"{d}/umbrella.xtc")
        core = u.select_atoms(f"protein and {CORE} and name CA")
        heavy = u.select_atoms(f"protein and {CORE} and not name H*")
        Pu = u.select_atoms("resname POPC and name P")
        Pl = u.select_atoms("resname POPE POPS and name P")
        OW = u.select_atoms("resname TIP3 SOL and name OW OH2")
        acyl = u.select_atoms("resname POPC POPE POPS and name C2* C3*")
        A = UP = LO = None
        A, UP, LO, TL, TF, WG, WL, AC, DP = ([] for _ in range(9))
        for ts in u.trajectory[-NFRAME:]:
            c = core.positions.mean(0)
            box = u.dimensions[:2]
            du = np.linalg.norm(Pu.positions[:, :2] - c[:2], axis=1)
            dl = np.linalg.norm(Pl.positions[:, :2] - c[:2], axis=1)
            if (du < 15).sum() < 3 or (du > 32).sum() < 3:
                continue
            upl, upf = Pu.positions[du < 15, 2].mean(), Pu.positions[du > 32, 2].mean()
            lol, lof = Pl.positions[dl < 15, 2].mean(), Pl.positions[dl > 32, 2].mean()
            UP.append((upl - upf) / 10); LO.append((lol - lof) / 10)
            TL.append((upl - lol) / 10); TF.append((upf - lof) / 10)
            DP.append((c[2] - upl) / 10)                     # 相对**局部**上叶磷面
            p = core.positions - c
            ax = np.linalg.svd(p)[2][0]
            A.append(np.degrees(np.arccos(abs(ax[2]))))
            mid = 0.5 * (Pu.positions[:, 2].mean() + Pl.positions[:, 2].mean())
            WG.append((np.abs(OW.positions[:, 2] - mid) < 10).sum())        # 全局,会高估
            lmid = local_midplane(Pu.positions, Pl.positions, OW.positions[:, :2], box)
            WL.append((np.abs(OW.positions[:, 2] - lmid) < 10).sum())       # 局部,正确
            AC.append((distance_array(heavy.positions, acyl.positions,
                                      box=u.dimensions) < 4).sum())
        rows.append(dict(win=w, xi=2.0 + 0.1 * w,
                         up=np.mean(UP), lo=np.mean(LO),
                         thL=np.mean(TL), thF=np.mean(TF),
                         depth=np.mean(DP), tilt=np.mean(A), tiltsd=np.std(A),
                         wg=np.mean(WG), wl=np.mean(WL), ac=np.mean(AC)))
        print(f"  win{w:2d} ok")
    np.save(f"{OUT}/perwin_T2.npy", rows, allow_pickle=True)
    print(f"-> perwin_T2.npy  ({len(rows)} 窗)")


def decay_profile():
    """膜形变随横向距离的衰减,用于 fig04 与盒子尺寸判断。"""
    bins = [(0, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5),
            (2.5, 3.0), (3.0, 3.5), (3.5, 4.0), (4.0, 4.93)]
    prof = {}
    for w in [0, 25]:
        d = f"03_umbrella_windows/T2/win{w}"
        u = mda.Universe(f"{d}/umbrella.tpr", f"{d}/umbrella.xtc")
        core = u.select_atoms(f"protein and {CORE} and name CA")
        Pu = u.select_atoms("resname POPC and name P")
        acc = {b: [] for b in bins}
        for ts in u.trajectory[-NFRAME:]:
            c = core.positions.mean(0)
            dd = np.linalg.norm(Pu.positions[:, :2] - c[:2], axis=1) / 10
            for lo, hi in bins:
                m = (dd >= lo) & (dd < hi)
                if m.sum() > 0:
                    acc[(lo, hi)].append(Pu.positions[m, 2].mean())
        ref = np.mean(acc[(4.0, 4.93)])          # 最外壳作零点
        prof[w] = [(0.5 * (lo + hi), (np.mean(v) - ref) / 10)
                   for (lo, hi), v in acc.items() if v]
    np.save(f"{OUT}/decay.npy", prof, allow_pickle=True)
    print("-> decay.npy")


def setup_coords():
    """平衡后构象的坐标,供 fig00 的 x-z 投影使用。"""
    u = mda.Universe("01_equilibration/ref/T2/step7_relax_final.gro")
    np.savez(f"{OUT}/setup_T2.npz",
             box=u.dimensions[:3] / 10,
             Pu=u.select_atoms("resname POPC and name P").positions / 10,
             Pl=u.select_atoms("resname POPE POPS and name P").positions / 10,
             Ps=u.select_atoms("resname POPS and name P").positions / 10,
             ca=u.select_atoms("protein and name CA").positions / 10,
             core=u.select_atoms(f"protein and {CORE} and name CA").positions / 10,
             krg=u.select_atoms("resid 28 29 30").positions / 10)
    print("-> setup_T2.npz")


if __name__ == "__main__":
    if not os.path.isdir("03_umbrella_windows"):
        sys.exit("请在 04-umbrella_sampling-single-helix/ 目录下运行")
    per_window()
    decay_profile()
    setup_coords()
