#!/usr/bin/env python3
"""fig12 的第 0 步:从平衡后构象导出 render_3d.pml 需要的 /tmp/pml/sys.pdb。

render_3d.pml 第一行硬编码 `load /tmp/pml/sys.pdb`,本脚本就是产生那个文件的。
之所以要中转一个 PDB 而不是让 PyMOL 直接读 .gro:PyMOL 读 GROMACS 的 .gro
会丢 resname 之外的分组信息,且盒子里 13 万原子渲染极慢 —— 这里先剔掉水和离子。

保留的内容(render_3d.pml 的选择语句依赖这些 resname,改动前先对齐):
    蛋白 + POPC / POPE / POPS 磷脂。水(TIP3/SOL)与 K/CL 全部丢弃。

运行:
    cd <04-umbrella_sampling-single-helix>
    ~/.conda/envs/md_env/bin/python3 <REPORT>/scripts/prepare_3d_pdb.py
"""
import os
import MDAnalysis as mda

SRC = "01_equilibration/ref/T2/step7_relax_final.gro"
OUT = "/tmp/pml/sys.pdb"

if not os.path.exists(SRC):
    raise SystemExit(f"找不到 {SRC} —— 请在 04-umbrella_sampling-single-helix/ 下运行")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
u = mda.Universe(SRC)
sel = u.select_atoms("protein or resname POPC POPE POPS")
sel.write(OUT)
print(f"{len(sel)} atoms -> {OUT}")
