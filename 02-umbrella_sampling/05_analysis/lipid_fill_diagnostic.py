#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
脂质填充诊断 / Lipid-filling diagnostic for in-membrane umbrella sampling.

坐实 PMF 不收平假象是否源于"膜内拉开 A–BC 时,间隙脂质填充未收敛"。
Tests whether the non-plateauing PMF is caused by slow lipid infill into the
A–BC gap (the #1 caveat in simulation_strategy.md).

思路 / Idea:
  对若干覆盖 RC 全程的窗口,统计 A-core 与 BC-core 二维 COM 中点处、半径 R 圆柱内
  的脂质头基 P 原子数(投影到 xy,含两叶)。与体相面密度比较:
    - 若间隙被脂质填满 -> 局部面密度 ≈ 体相 (ratio ~1)
    - 若留有空腔       -> 局部面密度 < 体相 (ratio < 1),且随 RC 增大而恶化
  再看每窗内"间隙脂质数 vs 时间":30 ns 末仍在上升 => 未收敛。

用法 / Usage:
  ~/.conda/envs/md_env/bin/python3 lipid_fill_diagnostic.py T3 [R_nm=1.0]
"""
import sys, os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda

def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")

PROJECT_ROOT = _find_project_root(Path(__file__).resolve().parent)

PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884", "#7030A0"]

SYS = sys.argv[1] if len(sys.argv) > 1 else "T3"
R = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0          # 圆柱半径 nm
R_A = R * 10.0                                                 # -> Å (MDAnalysis 用 Å)
WD = str(PROJECT_ROOT / "02-umbrella_sampling" / "03_umbrella_windows" / SYS)
NDX = f"{WD}/chain_index.ndx"
OUTDIR = str(PROJECT_ROOT / "02-umbrella_sampling" / "05_analysis" / "output")
os.makedirs(f"{OUTDIR}/images", exist_ok=True)
os.makedirs(f"{OUTDIR}/tables", exist_ok=True)


def read_ndx(path):
    groups, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith("["):
            cur = line.strip("[] "); groups[cur] = []
        elif line and cur:
            groups[cur] += [int(x) for x in line.split()]
    return groups


def probe_windows(wd):
    """选覆盖 RC 全程的一组窗口(每 ~4 个取 1),含首尾。"""
    wins = sorted(int(d[3:]) for d in os.listdir(wd)
                  if d.startswith("win") and os.path.exists(f"{wd}/{d}/umbrella.xtc"))
    if not wins:
        return []
    picks = sorted(set(wins[::max(1, len(wins) // 6)] + [wins[-1]]))
    return picks


def main():
    g = read_ndx(NDX)
    iA = np.array(g["chAc"]) - 1          # gmx 1-based -> 0-based
    iBC = np.array(g["BCc"]) - 1
    picks = probe_windows(WD)
    print(f"=== {SYS} 脂质填充诊断 | 圆柱 R={R} nm | 探测窗 {picks} ===")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    rc_mean, dens_ratio_mean, dens_ratio_end = [], [], []

    for k, w in enumerate(picks):
        d = f"{WD}/win{w:02d}"
        u = mda.Universe(f"{d}/umbrella.tpr", f"{d}/umbrella.xtc")
        A = u.atoms[iA]; BC = u.atoms[iBC]
        P = u.select_atoms("name P")               # 所有脂质头基磷 (POPC/POPE/POPS)
        NP = len(P)
        t, rc, gapdens = [], [], []
        for ts in u.trajectory:
            Lx, Ly = ts.dimensions[0], ts.dimensions[1]
            rA = A.center_of_mass()[:2]
            rBC = BC.center_of_mass()[:2]
            M = 0.5 * (rA + rBC)
            # xy 最小镜像距离
            dxy = P.positions[:, :2] - M
            dxy[:, 0] -= Lx * np.round(dxy[:, 0] / Lx)
            dxy[:, 1] -= Ly * np.round(dxy[:, 1] / Ly)
            n_gap = int(np.sum(dxy[:, 0]**2 + dxy[:, 1]**2 < R_A**2))
            bulk_dens = NP / (Lx * Ly)             # 投影面密度 (原子/Å²,含两叶)
            local_dens = n_gap / (np.pi * R_A**2)
            t.append(ts.time / 1000.0)             # ns
            rc.append(np.linalg.norm(rA - rBC) / 10.0)  # nm
            gapdens.append(local_dens / bulk_dens)      # 相对体相
        t, rc, gapdens = map(np.array, (t, rc, gapdens))
        col = PALETTE[k % len(PALETTE)]
        ax1.plot(t, gapdens, color=col, lw=1.5, label=f"win{w:02d}  RC≈{rc.mean():.2f} nm")
        rc_mean.append(rc.mean())
        dens_ratio_mean.append(gapdens[len(gapdens)//2:].mean())   # 后半程均值
        dens_ratio_end.append(gapdens[-min(50, len(gapdens)):].mean())
        print(f"  win{w:02d}: RC={rc.mean():.2f} nm  间隙/体相密度 后半程={dens_ratio_mean[-1]:.2f} "
              f"末段={dens_ratio_end[-1]:.2f}  P在隙={gapdens[-1]*NP/(u.dimensions[0]*u.dimensions[1])*np.pi*R_A**2:.0f}")

    ax1.axhline(1.0, ls="--", c="gray", lw=1, label="bulk density (filled)")
    ax1.set_xlabel("Time (ns)"); ax1.set_ylabel("Gap lipid density / bulk")
    ax1.set_title(f"{SYS}: gap-lipid filling vs time (per window)")
    ax1.legend(fontsize=8); ax1.set_ylim(0, 1.3)

    order = np.argsort(rc_mean)
    rc_mean = np.array(rc_mean)[order]
    dens_ratio_mean = np.array(dens_ratio_mean)[order]
    dens_ratio_end = np.array(dens_ratio_end)[order]
    ax2.plot(rc_mean, dens_ratio_mean, "o-", color=PALETTE[0], label="2nd-half mean")
    ax2.plot(rc_mean, dens_ratio_end, "s--", color=PALETTE[3], label="final ~1 ns")
    ax2.axhline(1.0, ls="--", c="gray", lw=1, label="fully filled")
    ax2.set_xlabel("Reaction coordinate RC = A–BC (nm)")
    ax2.set_ylabel("Gap lipid density / bulk")
    ax2.set_title(f"{SYS}: gap filling vs separation")
    ax2.legend(fontsize=8); ax2.set_ylim(0, 1.3)

    fig.tight_layout()
    out = f"{OUTDIR}/images/{SYS}_lipid_fill_diagnostic.png"
    fig.savefig(out, dpi=150)
    print(f"图已保存 / figure -> {out}")

    # 保存表
    tab = f"{OUTDIR}/tables/{SYS}_lipid_fill.csv"
    np.savetxt(tab, np.column_stack([rc_mean, dens_ratio_mean, dens_ratio_end]),
               delimiter=",", header="RC_nm,gap_dens_ratio_2ndhalf,gap_dens_ratio_final",
               comments="")
    print(f"表已保存 / table -> {tab}")
    # 判读
    far = dens_ratio_mean[rc_mean > rc_mean.max() * 0.7]
    if len(far) and far.mean() < 0.8:
        print(f"\n结论: 远端(RC>{rc_mean.max()*0.7:.1f}nm)间隙密度仅体相的 {far.mean():.0%} "
              f"=> 空腔未填满,坐实脂质填充不足假象。")
    else:
        print(f"\n结论: 远端间隙密度接近体相 => 填充基本OK,PMF爬升需另找原因。")


if __name__ == "__main__":
    main()
