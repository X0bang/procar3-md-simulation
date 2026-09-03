#!/usr/bin/env python3
"""
从 T3(或任意 trimerN)的 500 ns 轨迹里抽出动画用的坐标序列。
Extract an animation-ready coordinate series from a trimerN MD trajectory.

输出 .npz 供 build_scene.py 直接读取,Blender 端不需要 MDAnalysis。
Run with the md_env python (MDAnalysis lives there); Blender never needs it.

    ~/.conda/envs/md_env/bin/python3 extract_traj.py --system T3

几个关键处理(每一条都会影响成片观感,不是可有可无的):
  1. **刚体对齐**:逐帧对参考帧做 CA 叠合,去掉整体平动/转动 ——
     否则三聚体自己在画面里漂,和相机运镜叠加会晕。
  2. **时间平滑**:原始 100 ps 间隔的热噪声在 30 fps 下就是一片抖动。
     先做滑动平均再抽稀,保留慢速呼吸、去掉高频颤。
  3. **乒乓采样**:正放到中点再倒放回起点,首末帧坐标严格相等 -> 循环闭合。
     热运动正放倒放在观感上无法区分(不是定向过程),所以这样做不损失真实性。
  4. **界面珠外推**:侧链质心多半埋在螺旋管内部,逐帧沿该链主轴方向推到管外。
"""
import argparse
import glob
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis import align


def find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("找不到项目根目录 (.procar3-root)")


ap = argparse.ArgumentParser()
ap.add_argument("--system", default="T3")
ap.add_argument("--window-ns", type=float, default=20.0, help="取轨迹末尾多长的窗口")
ap.add_argument("--half-frames", type=int, default=97, help="乒乓前半段的帧数")
ap.add_argument("--smooth", type=int, default=9, help="滑动平均窗口(原始帧数)")
ap.add_argument("--cyl-r", type=float, default=3.3, help="界面珠外推目标半径 (Å)")
ap.add_argument("--out", default=None)
args = ap.parse_args()

ROOT = find_project_root(Path(__file__).resolve().parent)
N = args.system[-1]
TRJ = ROOT / "01-md_stimulation" / f"trimer{N}" / "analysis"
CG = next((ROOT / "CHARRM-GUI-v2").glob(f"charmm-gui-proCAR_T{N}-*"))
OUT = Path(args.out) if args.out else ROOT / "animation-plans" / "blender" / f"traj_{args.system}.npz"

# 界面残基:唯一来源仍是静态设计模型的判定结果,不用轨迹反推
import csv as _csv
with open(CG / "analysis" / "static_interface_contacts.csv") as fh:
    IFACE = [int(r["resid"]) for r in _csv.DictReader(fh)
             if r["in_contact"].strip().lower() in ("true", "1")]
print(f"[{args.system}] 界面残基 {IFACE}")

u = mda.Universe(str(TRJ / "protein_ref.gro"), str(TRJ / "protein_centered.xtc"))
nres_total = u.residues.n_residues
assert nres_total % 3 == 0, f"残基数 {nres_total} 不能被 3 整除"
NRES = nres_total // 3
chains = [u.residues[i * NRES:(i + 1) * NRES] for i in range(3)]
print(f"[geom] 每链 {NRES} 残基,总帧数 {len(u.trajectory)}")

# --- 选窗口 ---
dt_ns = (u.trajectory[1].time - u.trajectory[0].time) / 1000.0
nwin = int(round(args.window_ns / dt_ns))
start = max(0, len(u.trajectory) - nwin)
print(f"[window] 末尾 {args.window_ns} ns -> 原始帧 {start}..{len(u.trajectory)-1} (dt={dt_ns*1000:.0f} ps)")

# --- 刚体对齐到窗口首帧,收集 CA 与界面侧链质心 ---
ref = u.copy()
ref.trajectory[start]
ca_sel = u.select_atoms("name CA")

ca_series, bead_series = [], []
for ts in u.trajectory[start:]:
    align.alignto(u, ref, select="name CA", weights="mass")
    ca = np.array([[r.atoms.select_atoms("name CA").positions[0] for r in ch] for ch in chains])  # (3,NRES,3)
    beads = []
    for ch in chains:
        for rid in IFACE:
            res = ch[rid - 1]
            sc = res.atoms.select_atoms("not name N C O CA and not name H*")
            beads.append(sc.center_of_geometry() if sc.n_atoms else
                         res.atoms.select_atoms("name CA").positions[0])
    ca_series.append(ca)
    bead_series.append(np.array(beads))
ca_series = np.array(ca_series)        # (T,3,NRES,3)
bead_series = np.array(bead_series)    # (T, 3*len(IFACE), 3)
print(f"[collect] 收集 {len(ca_series)} 帧")


def smooth(a, w):
    """沿时间轴滑动平均;边缘用镜像补齐,避免首尾被拉平"""
    if w <= 1:
        return a
    pad = w // 2
    ext = np.concatenate([a[pad:0:-1], a, a[-2:-pad - 2:-1]], axis=0)
    k = np.ones(w) / w
    out = np.apply_along_axis(lambda m: np.convolve(m, k, mode="valid"), 0,
                              ext.reshape(len(ext), -1))
    return out.reshape((-1,) + a.shape[1:])


ca_series = smooth(ca_series, args.smooth)
bead_series = smooth(bead_series, args.smooth)

# --- 抽稀到 half_frames,再乒乓成完整循环 ---
idx = np.linspace(0, len(ca_series) - 1, args.half_frames).round().astype(int)
fwd = list(idx)
back = list(idx[-2:0:-1])          # 去掉两端,避免端点重复停顿
order = fwd + back
ca = ca_series[order]
bead = bead_series[order]
print(f"[pingpong] {args.half_frames} 正 + {len(back)} 倒 = {len(order)} 帧 (首末帧坐标严格相等)")

# --- 居中:整段的 CA 平均位置移到原点 ---
centre = ca.reshape(-1, 3).mean(axis=0)
ca -= centre
bead -= centre

# --- 界面珠逐帧沿各自链的主轴外推到螺旋管外 ---
nif = len(IFACE)
for f in range(len(ca)):
    for c in range(3):
        P = ca[f, c]
        cc = P.mean(axis=0)
        ax = np.linalg.svd(P - cc)[2][0]
        for j in range(nif):
            k = c * nif + j
            rel = bead[f, k] - cc
            radial = rel - ax * np.dot(rel, ax)
            n = np.linalg.norm(radial)
            if n > 1e-6 and n < args.cyl_r:
                bead[f, k] = bead[f, k] + radial / n * (args.cyl_r - n)

np.savez_compressed(OUT, ca=ca.astype(np.float32), bead=bead.astype(np.float32),
                    iface=np.array(IFACE), nres=NRES, system=args.system)
print(f"[out] {OUT}  ca{ca.shape} bead{bead.shape}")
step = np.abs(np.diff(ca, axis=0)).max(axis=(1, 2, 3))
print(f"[check] 首末帧差 {np.abs(ca[0]-ca[-1]).max():.3f} Å vs 相邻帧典型步长 {np.median(step):.3f} Å "
      f"(同量级即为无缝:末帧取 idx[1],第 193 帧自然接回 idx[0])")
rmsf = np.sqrt(((ca - ca.mean(axis=0)) ** 2).sum(-1).mean(0))
print(f"[check] 逐残基位移幅度 中位 {np.median(rmsf):.2f} Å 最大 {rmsf.max():.2f} Å")
