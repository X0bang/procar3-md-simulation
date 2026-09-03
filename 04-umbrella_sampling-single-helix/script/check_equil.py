#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""平衡收敛体检 —— SMD 之前的人工核验关卡。

用法:  ~/.conda/envs/md_env/bin/python3 script/check_equil.py [T1 T2 T3 T4]

四项检查(依据 plan.md §4.1 / §3.2):
  1. 盒子 XY 是否收缩到位。建库 101.1 Å,按实测收缩率 −2.8% 预期落在 ~98 Å。
     没怎么收缩 = 膜还没弛豫到平衡面积,此时开 SMD 等于在一个被撑开的膜里拉。
  2. 每脂面积是否落回平衡值。⚠️ 本脚本用**裸公式** box_x*box_y/每叶脂质数,**不扣蛋白截面**,
     所以不能直接对照 plan.md §4.1 的 62/54 —— 那两个数是按 300 Å²/链扣过蛋白的口径。
     同口径换算到本体系(单链、147/170 张脂质),平衡后应读到 ≈ 65.5-66.5 / 56.5-57.5 Å²。
  3. 螺旋倾角。三聚体里实测 22–24°;单链没有另两条链支撑,预期**更大**。
     这个数同时回答"拉出去会不会躺平"—— 起点已经很斜的话,倾倒的能垒就低。
  4. KRG 是否仍在下叶(POPE/POPS 侧)。平衡过程中理论上不会翻转,但必须确认。

⚠️ 本脚本只**报告事实**,不判定通过与否 —— 阈值需要人来看。
"""
import sys, os, glob
from pathlib import Path
import numpy as np


def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")


PROJECT_ROOT = _find_project_root(Path(__file__).resolve().parent)
ROOT = str(PROJECT_ROOT / "04-umbrella_sampling-single-helix")
SCRATCH = ROOT
NRES = {"T1": 29, "T2": 30, "T3": 30, "T4": 31}
BUILD_XY = {"T1": 101.14, "T2": 101.10, "T3": 101.11, "T4": 101.19}


def read_gro(path):
    L = open(path).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[2 + n].split()[:3]]
    at = []
    for l in L[2:2 + n]:
        at.append((int(l[0:5]), l[5:10].strip(), l[10:15].strip(),
                   float(l[20:28]), float(l[28:36]), float(l[36:44])))
    return at, box


def analyse(T):
    gro = f"{ROOT}/01_equilibration/ref/{T}/step7_relax_final.gro"
    if not os.path.exists(gro):
        gro = f"{SCRATCH}/01_equilibration/{T}/step7_relax.gro"
    if not os.path.exists(gro):
        return None
    at, box = read_gro(gro)

    # ---- 1) 盒子 ----
    xy = box[0] * 10.0
    shrink = (xy - BUILD_XY[T]) / BUILD_XY[T] * 100

    # ---- 2) 每脂面积 ----
    P = [(rn, z) for _, rn, an, x, y, z in at if an == "P" and rn in ("POPC", "POPE", "POPS")]
    # ⚠️ 分叶**按脂质种类**,不按 z 的统计量。本体系上叶纯 POPC、下叶纯 POPE+POPS,
    #    而 flip-flop 是小时-天量级,30 ns 内不可能发生 —— 所以种类就是叶层的确凿标签。
    #    踩过的坑:用 z 的**中位数**做分界会按定义把集合劈成两半(实测得 158/159,
    #    而真实是 147/170),把一个正常的膜误报成"发生了 flip-flop";
    #    用**均值**则会被脂质多的一侧压偏。两种统计量都不可靠。
    zs = np.array([p[1] for p in P])
    up_z = np.array([z for rn, z in P if rn == "POPC"])
    lo_z = np.array([z for rn, z in P if rn in ("POPE", "POPS")])
    n_up, n_lo = len(up_z), len(lo_z)
    mid = (up_z.mean() + lo_z.mean()) / 2
    # 几何自检:按种类分的两组必须真的在 z 上分开(否则说明真出事了)
    leaflet_sep = up_z.min() > lo_z.max()
    # 零成本哨兵:脂质翻转(flip-flop)会同时污染 APL、P–P、膜心和 KRG 判定
    lipid_ok = (n_up == 147 and n_lo == 170) and leaflet_sep
    area = box[0] * box[1] * 100          # nm^2 -> A^2
    apl_up, apl_lo = area / n_up, area / n_lo
    upper_z = up_z.mean(); lower_z = lo_z.mean()
    pp = (upper_z - lower_z) * 10

    # ---- 3) 螺旋倾角(核心 CA 的 SVD 主轴 vs z)----
    PROT = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU",
            "LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
    ca = [(ri, np.array([x, y, z])) for ri, rn, an, x, y, z in at
          if an == "CA" and rn in PROT]
    ca.sort(key=lambda t: t[0])
    # 唯一的静默错位点:relax 后若有残基丢失/改名,下面的切片会悄悄取错残基
    assert len(ca) == NRES[T], f"{T}: CA 数 {len(ca)} != 预期 {NRES[T]}"
    X = np.array([c[1] for c in ca])
    core = X[6:NRES[T] - 6]                       # 去两端各 6 个残基,与 pull 组一致
    C = core - core.mean(0)
    ax = np.linalg.svd(C, full_matrices=False)[2][0]
    tilt = np.degrees(np.arccos(min(1.0, abs(ax[2]))))

    # ---- 4) KRG 朝向 ----
    nter_z, cter_z = X[0][2], X[-1][2]
    mid_z = (upper_z + lower_z) / 2
    krg_side = "下叶(PE/PS)✅" if cter_z < mid_z else "上叶(PC)❌"

    # 拉出侧水层:§4.1(b) 要求 z_max 处竖直螺旋顶端(高出磷平面 3.0 nm)之上再留 1.5 nm 本体水
    water_top = (box[2] - upper_z) * 10
    return dict(sep=leaflet_sep, lipid_ok=lipid_ok, water_top=water_top, xy=xy, shrink=shrink, n_up=n_up, n_lo=n_lo, apl_up=apl_up,
                apl_lo=apl_lo, pp=pp, tilt=tilt, nter=nter_z, cter=cter_z,
                mid=mid_z, krg=krg_side, boxz=box[2] * 10)


def main():
    systems = sys.argv[1:] or ["T1", "T2", "T3", "T4"]
    res = {T: analyse(T) for T in systems}
    ok = {T: r for T, r in res.items() if r}
    if not ok:
        print("还没有任何体系跑完 relax。"); return 1

    print("=" * 74)
    print("  平衡收敛体检 —— SMD 前的人工核验")
    print("=" * 74)

    print("\n【1】盒子 XY 收缩(建库 ~101.1 Å,按实测收缩率预期 ~98 Å)")
    print(f"  {'':4s} {'建库 (Å)':>10s} {'平衡后 (Å)':>12s} {'收缩':>9s} {'盒子 Z (Å)':>12s}")
    for T, r in ok.items():
        print(f"  {T:4s} {BUILD_XY[T]:10.2f} {r['xy']:12.2f} {r['shrink']:8.2f}% {r['boxz']:12.1f}")

    print("\n【2】每脂面积 —— 裸公式,未扣蛋白截面(≈180 Å²,约占 +1.5~3%)")
    print("     建库初值 69.6 / 60.2;**平衡后预期 65.5-66.5 / 56.5-57.5 Å²**")
    print("     (不要对照 plan.md 的 62/54 —— 那是扣过蛋白的口径,不可比)")
    print("     P–P 厚度:建库 ~37.3 Å,**平衡后应增厚到 ~40 Å**;没长上去比 APL 更能说明膜没弛豫")
    print(f"  {'':4s} {'上叶数':>7s} {'下叶数':>7s} {'上叶 APL':>10s} {'下叶 APL':>10s} {'P–P 厚 (Å)':>12s}")
    for T, r in ok.items():
        print(f"  {T:4s} {r['n_up']:7d} {r['n_lo']:7d} {r['apl_up']:10.2f} {r['apl_lo']:10.2f} {r['pp']:12.2f}")

    print("\n【3】螺旋核心倾角(三聚体里实测 22–24°;单链无支撑,预期更大)")
    for T, r in ok.items():
        note = "比三聚体更斜 ✓" if r["tilt"] > 24 else ("与三聚体相当" if r["tilt"] > 15 else "⚠ 偏直,意外")
        print(f"  {T:4s} 倾角 = {r['tilt']:5.1f}°   {note}")

    print("\n【4】拉出侧水层(需 ≥ 45 Å:竖直螺旋顶端高出磷平面 30 Å + 15 Å 本体水)")
    for T, r in ok.items():
        flag = "✓" if r["water_top"] >= 45 else "⚠ 不足"
        print(f"  {T:4s} 上叶磷平面到盒顶 = {r['water_top']:5.1f} Å  {flag}")

    print("\n【5】脂质数与叶层分离(按种类分叶:上=POPC,下=POPE+POPS)")
    for T, r in ok.items():
        print(f"  {T:4s} 上 {r['n_up']} / 下 {r['n_lo']}  两叶 z 完全分开={'✓' if r['sep'] else '⚠ 有交叠'}"
              f"  {'✓' if r['lipid_ok'] else '⚠'}")

    print("\n【6】拓扑朝向(C 端 KRG 必须仍在下叶 PE/PS 侧)")
    for T, r in ok.items():
        print(f"  {T:4s} N端 z={r['nter']:5.2f}  C端 z={r['cter']:5.2f}  膜心 z={r['mid']:5.2f} nm  ->  {r['krg']}")

    print("\n" + "=" * 74)
    bad = [T for T, r in ok.items() if "❌" in r["krg"]]
    if bad:
        print(f"  ✗ {', '.join(bad)} 的 KRG 朝向翻转了 —— 必须查明原因,不能直接开 SMD。")
    else:
        print("  拓扑朝向四个体系全部保持正确。其余三项请对照上面的预期人工判断。")
    print("=" * 74)
    return 0


if __name__ == "__main__":
    sys.exit(main())
