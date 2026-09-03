#!/usr/bin/env python3
"""
抽取全体系(蛋白 + 脂双层 + 水 + 离子)轨迹,供正式 MD 过程动画使用。
Extract the full system trajectory for the formal MD-process animation.

与主页卡片动图(animation-plans/)的区别:
  * 那个是示意性的:膜是一块深色剪影板,没有水
  * 这个是**写实**的:真实脂质、真实水分子,全部按 MD 里的实际位置逐帧呈现

    ~/.conda/envs/md_env/bin/python3 extract_md_full.py --system T3 --frames 360

处理说明:
  1. **只去平动、不去转动**:把蛋白居中即可。刻意保留盒子轴对齐 ——
     正式 MD 视频要展示周期性盒子,做刚体转动对齐会把盒子拧歪。
  2. **逐残基 wrap**:分子不被周期边界切断。水分子跨边界时会从一侧"跳"到另一侧,
     但水分子彼此不可分辨、数量又多,视觉上察觉不到。
  3. **不抽稀**:全体系才 18k 原子,水全留(3206 个氧),脂质全留,忠实呈现密度。
"""
import argparse
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from MDAnalysis import transformations as trans


def find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("找不到项目根目录 (.procar3-root)")


ap = argparse.ArgumentParser()
ap.add_argument("--system", default="T3")
ap.add_argument("--frames", type=int, default=360, help="输出帧数(从 500 ns 均匀抽样)")
ap.add_argument("--out", default=None)
args = ap.parse_args()

ROOT = find_project_root(Path(__file__).resolve().parent)
N = args.system[-1]
TR = ROOT / "01-md_stimulation" / f"trimer{N}" / "outfile"
CG = next((ROOT / "CHARRM-GUI-v2").glob(f"charmm-gui-proCAR_T{N}-*"))
OUT = Path(args.out) if args.out else (ROOT / "01-md_stimulation" / "md_animation" /
                                       "infile" / f"mdfull_{args.system}.npz")
OUT.parent.mkdir(parents=True, exist_ok=True)

import csv as _csv
with open(CG / "analysis" / "static_interface_contacts.csv") as fh:
    IFACE = [int(r["resid"]) for r in _csv.DictReader(fh)
             if r["in_contact"].strip().lower() in ("true", "1")]

u = mda.Universe(str(TR / "step7_production.tpr"), str(TR / "step7_production.xtc"))
prot = u.select_atoms("protein")
lip = u.select_atoms("resname POPC POPE POPS and not name H*")
wat = u.select_atoms("resname TIP3 and name OH2")
ion = u.select_atoms("resname POT CLA SOD")

# 只居中、不转动:正式 MD 视频要展示周期盒,刚体转动对齐会把盒子拧歪
u.trajectory.add_transformations(
    trans.unwrap(u.atoms),
    trans.center_in_box(prot, center="geometry", wrap=False),
    trans.wrap(u.atoms, compound="residues"),
)

NRES = prot.n_residues // 3
chains = [prot.residues[i * NRES:(i + 1) * NRES] for i in range(3)]
print(f"[{args.system}] 每链 {NRES} 残基 | 脂质重原子 {lip.n_atoms} | 水 {wat.n_atoms} | 离子 {ion.n_atoms}")
print(f"[iface] {IFACE}")

idx = np.linspace(0, len(u.trajectory) - 1, args.frames).round().astype(int)
ca_l, bead_l, lip_l, wat_l, ion_l, t_l, box_l = [], [], [], [], [], [], []
for k, fi in enumerate(idx):
    ts = u.trajectory[fi]
    ca_l.append(np.array([[r.atoms.select_atoms("name CA").positions[0] for r in ch] for ch in chains]))
    beads = []
    for ch in chains:
        for rid in IFACE:
            res = ch[rid - 1]
            sc = res.atoms.select_atoms("not name N C O CA and not name H*")
            beads.append(sc.center_of_geometry() if sc.n_atoms
                         else res.atoms.select_atoms("name CA").positions[0])
    bead_l.append(np.array(beads))
    lip_l.append(lip.positions.copy())
    wat_l.append(wat.positions.copy())
    ion_l.append(ion.positions.copy())
    t_l.append(ts.time / 1000.0)
    box_l.append(ts.dimensions[:3].copy())
    if k % 60 == 0:
        print(f"  frame {k}/{args.frames}  t={ts.time/1000:.1f} ns")

ca = np.array(ca_l, dtype=np.float32)
centre = ca.reshape(-1, 3).mean(axis=0)
np.savez_compressed(
    OUT,
    ca=ca - centre,
    bead=np.array(bead_l, dtype=np.float32) - centre,
    lipid=np.array(lip_l, dtype=np.float32) - centre,
    water=np.array(wat_l, dtype=np.float32) - centre,
    ion=np.array(ion_l, dtype=np.float32) - centre,
    lipid_resname=np.array([a.resname for a in lip], dtype="U4"),
    time_ns=np.array(t_l, dtype=np.float32),
    box=np.array(box_l, dtype=np.float32),
    iface=np.array(IFACE), nres=NRES, system=args.system,
)
sz = OUT.stat().st_size / 1e6
print(f"[out] {OUT}  ({sz:.1f} MB)  {args.frames} 帧, t = {t_l[0]:.1f} .. {t_l[-1]:.1f} ns")
