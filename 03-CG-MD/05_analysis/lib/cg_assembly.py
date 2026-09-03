#!/usr/bin/env python3
"""CG 自发组装分析核心库 (core library for CG-MD self-assembly analysis).

回答的问题 (the question): 三条各自插入膜的 proCAR TM 螺旋,能不能自发从分开状态组装成
三聚体、多快、多稳 —— 并用设计界面做验伪,排除 MARTINI 蛋白-蛋白"过黏"造成的非特异聚集假阳性。

这个库只做"纯计算",不画图 (this module is compute-only, no plotting): notebook 负责可视化,
`assembly_analysis.py` 负责无头批处理,两者都 import 这里的函数,保证判据完全一致
(both the notebooks and the headless CLI import these functions so the criterion is identical).

关键方法学 (key methodology, 见 plan.md / CLAUDE.md):
  * 组装判据 = 三条链**BB 骨架珠两两最小镜像距离** + 阈值 + **持续时间**
    (assembly = inter-chain BB-bead minimum-image distance below a cutoff, sustained for a hold time;
    the sustained requirement rejects incidental brush-by contacts).
  * 分级 (staged): 二聚体中间态 (dimer) → 三聚体 (trimer),用三条 pair 的接触图连通性判定
    (from the 3 pair-contact booleans, the connected-component size over {A,B,C} gives dimer=2 / trimer=3).
  * 界面验伪 (interface falsification): 自组装界面的逐残基占据率 vs 设计静态界面
    (`static_interface_contacts.py` 的 in_contact 列),看 MARTINI 组出来的界面是否复现设计界面。
  * PBC: 链间距离一律用**最小镜像**(box-aware `distance_array`),不需要先做整分子 unwrap
    —— 逐珠对独立取最小镜像即真实最近接近距离 (per bead-pair min-image = true closest approach).

在 md_env 环境跑 (run in the md_env conda env): MDAnalysis 2.x + numpy。
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, self_distance_array

# 三条链固定标签,pair 顺序固定 (fixed chain labels; fixed pair order) —— 全库、所有输出表一致
CHAIN_LABELS = ("A", "B", "C")
PAIR_LABELS = ("AB", "AC", "BC")          # itertools.combinations(range(3), 2) 的顺序
PAIR_INDICES = tuple(itertools.combinations(range(3), 2))   # ((0,1),(0,2),(1,2))


# --------------------------------------------------------------------------- #
# 载入 & 分链 (loading & chain splitting)
# --------------------------------------------------------------------------- #
def parse_ndx_group(ndx_path, group="SOLU"):
    """从 GROMACS index.ndx 读取某个组的原子号 (read one group's atom ids from an index.ndx).

    返回 1-based 原子号数组 (returns 1-based atom ids, as gmx writes them). SOLU = 三条蛋白链
    (SOLU is the three protein chains), 与 run_stability_analysis.sh 里"把 SOLU 切三等分"的约定同源。
    """
    ndx_path = Path(ndx_path)
    ids, cur, capture = [], None, False
    for line in ndx_path.read_text().splitlines():
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            cur = s[1:-1].strip()
            capture = (cur == group)
            continue
        if capture and s:
            ids.extend(int(x) for x in s.split())
    if not ids:
        raise RuntimeError(f"group [{group}] not found or empty in {ndx_path}")
    return np.array(sorted(ids), dtype=int)


@dataclass
class CGSystem:
    """一个装好的 CG 体系 + 三条链的 AtomGroup 句柄 (a loaded CG system + per-chain handles)."""
    universe: mda.Universe
    natoms_per_chain: int
    chains: list                # 3 x AtomGroup, 全部珠 (all beads of each chain)
    chains_bb: list             # 3 x AtomGroup, 仅 BB 珠 (BB beads only)
    nbb_per_chain: int
    frame_dt_ns: float          # 帧间隔 (frame spacing, ns)

    @property
    def n_frames(self):
        return self.universe.trajectory.n_frames


def load_cg_system(tpr, xtc, ndx, solu_group="SOLU"):
    """载入 CG 生产轨迹并把蛋白切成三条链 (load a CG production run and split protein into 3 chains).

    蛋白 = index.ndx 的 SOLU 组 (protein = the SOLU index group); 三个拷贝在拓扑 [molecules] 里
    连续排在最前,所以 SOLU 排序后可直接三等分 (the 3 copies are the leading contiguous block,
    so the sorted SOLU ids split cleanly into thirds), 与稳定性分析脚本切链方式完全一致。
    每条链内按珠名 "BB" 选出骨架珠 (BB backbone beads selected by bead name within each chain).
    """
    u = mda.Universe(str(tpr), str(xtc))
    solu_ids0 = parse_ndx_group(ndx, solu_group) - 1        # -> 0-based
    if len(solu_ids0) % 3 != 0:
        raise RuntimeError(f"[{solu_group}] has {len(solu_ids0)} atoms, not divisible by 3 chains")
    nat = len(solu_ids0) // 3
    protein = u.atoms[solu_ids0]

    chains, chains_bb = [], []
    for i in range(3):
        ch = protein[i * nat:(i + 1) * nat]
        bb = ch.select_atoms("name BB")
        if len(bb) == 0:
            raise RuntimeError(f"chain {CHAIN_LABELS[i]}: no BB beads (check bead naming in the tpr)")
        chains.append(ch)
        chains_bb.append(bb)

    nbb = len(chains_bb[0])
    if any(len(b) != nbb for b in chains_bb):
        raise RuntimeError(f"chains have unequal BB counts: {[len(b) for b in chains_bb]}")

    # 帧间隔 (frame spacing): 优先用轨迹的 dt,退回到手动 (use trajectory dt, else fall back)
    dt_ns = float(u.trajectory.dt) / 1000.0 if u.trajectory.dt else 0.0
    return CGSystem(u, nat, chains, chains_bb, nbb, dt_ns)


# --------------------------------------------------------------------------- #
# 链间 BB 最小距离时间序列 (inter-chain BB min-distance time series)
# --------------------------------------------------------------------------- #
def interchain_bb_mindist(sys: CGSystem, start=None, stop=None, step=None):
    """逐帧算三条链两两之间的 BB 珠最小镜像距离 (per-frame min-image BB-bead distance for all 3 pairs).

    返回 (times_ns, dists_nm)  ——  times_ns: (n,) ; dists_nm: (n, 3),列顺序 = PAIR_LABELS (AB, AC, BC)。
    用 box-aware distance_array 取最小镜像,所以链跨周期边界也没关系 (min-image, so PBC-wrapped
    chains are handled without unwrapping). step 可用来抽帧加速/自检 (step strides frames for speed/smoke-tests).
    """
    times, rows = [], []
    for ts in sys.universe.trajectory[start:stop:step]:
        box = ts.dimensions
        pos = [c.positions for c in sys.chains_bb]
        drow = []
        for a, b in PAIR_INDICES:
            d = distance_array(pos[a], pos[b], box=box).min() / 10.0   # Angstrom -> nm
            drow.append(d)
        times.append(ts.time / 1000.0)                                 # ps -> ns
        rows.append(drow)
    return np.asarray(times, float), np.asarray(rows, float)


# --------------------------------------------------------------------------- #
# 组装判据 (assembly criterion): 阈值 + 持续时间 + 分级
# --------------------------------------------------------------------------- #
def _sustained(mask, min_run):
    """把布尔序列里长度 >= min_run 的 True 段保留,短的抹掉 (keep only True runs >= min_run frames).

    用来实现"持续接触才算数"(the 'contact must be sustained' rule): 抹掉偶然擦碰
    (removes incidental one-off brush contacts) 而不改变真正稳定接触段。返回同长布尔序列。
    """
    mask = np.asarray(mask, bool)
    out = np.zeros_like(mask)
    n = len(mask)
    i = 0
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            if j - i >= min_run:
                out[i:j] = True
            i = j
        else:
            i += 1
    return out


def _connected_size(c_ab, c_ac, c_bc):
    """给定三条 pair 的接触布尔,返回最大连通分量的大小 (largest connected-component size over {A,B,C}).

    2 = 二聚体 (dimer), 3 = 三聚体 (trimer, 含 A-B-C 线性排列也算三条连通)。
    """
    adj = {0: set(), 1: set(), 2: set()}
    for (a, b), c in zip(PAIR_INDICES, (c_ab, c_ac, c_bc)):
        if c:
            adj[a].add(b)
            adj[b].add(a)
    best = 1
    seen = set()
    for s in range(3):
        if s in seen:
            continue
        stack, comp = [s], 0
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp += 1
            stack.extend(adj[x] - seen)
        best = max(best, comp)
    return best


@dataclass
class AssemblyResult:
    times_ns: np.ndarray
    dists_nm: np.ndarray                 # (n, 3) pair distances
    pair_contact: np.ndarray             # (n, 3) bool, sustained
    cluster_size: np.ndarray             # (n,) int in {1,2,3}
    closed_trimer: np.ndarray            # (n,) bool: all 3 pairs in contact
    cutoff_nm: float
    hold_ns: float
    dimer_fpt_ns: float | None           # first-passage time to a sustained dimer
    trimer_fpt_ns: float | None          # first-passage time to a sustained trimer
    frac_dimer: float                    # fraction of frames with cluster >= 2
    frac_trimer: float                   # fraction of frames with cluster == 3
    final_state: str                     # 'monomers' | 'dimer' | 'trimer'


def detect_assembly(times_ns, dists_nm, cutoff_nm=0.65, hold_ns=200.0):
    """从链间 BB 最小距离时间序列判定组装 (classify assembly from the inter-chain BB min-dist series).

    cutoff_nm: BB-BB 最小距离低于此值算该 pair"接触"(a pair is 'in contact' below this BB-BB min dist).
    hold_ns:   接触/组装态必须连续维持这么久才算数 (contact/assembly must persist this long to count).

    返回 AssemblyResult。first-passage time = 满足持续条件的那一段的**起始**时刻
    (first-passage = the START of the sustained run, not where the hold window ends).
    """
    times_ns = np.asarray(times_ns, float)
    dists_nm = np.asarray(dists_nm, float)
    n = len(times_ns)
    frame_dt = np.median(np.diff(times_ns)) if n > 1 else 1.0
    min_run = max(1, int(round(hold_ns / frame_dt)))

    raw_contact = dists_nm <= cutoff_nm                      # (n, 3)
    pair_contact = np.column_stack([_sustained(raw_contact[:, k], min_run) for k in range(3)])

    cluster = np.array([_connected_size(*pair_contact[i]) for i in range(n)], dtype=int)
    closed = pair_contact.all(axis=1)

    def _first_true_start(boolseries):
        """第一段长度 >= min_run 的 True 的起点时刻 (start time of first sustained True run)."""
        sustained = _sustained(boolseries, min_run)
        idx = np.argmax(sustained) if sustained.any() else None
        return float(times_ns[idx]) if idx is not None and sustained[idx] else None

    dimer_fpt = _first_true_start(cluster >= 2)
    trimer_fpt = _first_true_start(cluster >= 3)

    frac_dimer = float(np.mean(cluster >= 2))
    frac_trimer = float(np.mean(cluster >= 3))
    last = cluster[-1] if n else 1
    final = {1: "monomers", 2: "dimer", 3: "trimer"}[int(last)]

    return AssemblyResult(
        times_ns=times_ns, dists_nm=dists_nm, pair_contact=pair_contact,
        cluster_size=cluster, closed_trimer=closed, cutoff_nm=cutoff_nm, hold_ns=hold_ns,
        dimer_fpt_ns=dimer_fpt, trimer_fpt_ns=trimer_fpt,
        frac_dimer=frac_dimer, frac_trimer=frac_trimer, final_state=final,
    )


# --------------------------------------------------------------------------- #
# 自组装界面的逐残基占据率 (per-residue occupancy of the self-assembled interface)
# --------------------------------------------------------------------------- #
def per_residue_interface_occupancy(sys: CGSystem, window_frames=None,
                                    cutoff_nm=0.60, use_all_beads=True,
                                    start=None, stop=None, step=None):
    """自组装界面:每条链每个残基,在(晚期)窗口里贴着另外两条链的时间占比
    (self-assembled interface: for each chain-residue, the fraction of frames its min-image distance
    to the other two chains is within cutoff).

    window_frames: 只统计轨迹最后这么多帧 (restrict to the last N frames, i.e. the assembled window);
                   None = 全轨迹 (whole trajectory). use_all_beads: True 用全部珠(BB+SC),False 只用 BB。
    返回 dict: {'resids': (nres,), 'occ': (3, nres) per-chain occupancy, 'occ_mean': (nres,) 三链平均,
               'resnames': (nres,) list}。残基编号 1..nres,与静态 PDB 对齐 (resids 1..nres, aligned to the static PDB).
    """
    groups = sys.chains if use_all_beads else sys.chains_bb
    # 三条蛋白拷贝在 tpr 里常是**连续**残基编号(1..30 / 31..60 / 61..90),所以一律按**每链局部位置**
    # 对齐,残基标签取 1..nres,与静态 PDB 的每链 1..nres 编号一致 (align by per-chain LOCAL residue
    # position -> label 1..nres, matching the static PDB's per-chain numbering; NOT by raw resid).
    nres = len(groups[0].residues)
    resids = np.arange(1, nres + 1)
    resnames = list(groups[0].residues.resnames)

    # 每条链: 局部残基位置 k(0..nres-1) -> 该残基在该链 group 里的**珠(原子)**索引
    # (per chain: local residue position k -> the BEAD indices within the group, so row_min[idx] is valid)
    res_atom_idx = []
    for g in groups:
        local_of = {rix: k for k, rix in enumerate(g.residues.resindices)}   # 全局 resindex -> 局部位置
        bead_local = np.array([local_of[rix] for rix in g.atoms.resindices])
        res_atom_idx.append([np.where(bead_local == k)[0] for k in range(nres)])

    # 决定统计哪些帧 (which frames to score)
    all_ts = list(range(sys.n_frames))[start:stop:step]
    if window_frames is not None:
        all_ts = all_ts[-int(window_frames):]
    counts = np.zeros((3, nres), dtype=float)
    nscored = 0

    traj = sys.universe.trajectory
    for fi in all_ts:
        ts = traj[fi]
        box = ts.dimensions
        pos = [g.positions for g in groups]
        for c in range(3):
            others = np.vstack([pos[o] for o in range(3) if o != c])
            dmat = distance_array(pos[c], others, box=box) / 10.0     # (nbeads_c, nother) nm
            row_min = dmat.min(axis=1)                                # 每个珠到另两链的最近距离
            for ri, idx in enumerate(res_atom_idx[c]):
                if len(idx) and row_min[idx].min() <= cutoff_nm:
                    counts[c, ri] += 1.0
        nscored += 1

    occ = counts / max(nscored, 1)
    return {
        "resids": resids, "resnames": resnames,
        "occ": occ, "occ_mean": occ.mean(axis=0),
        "n_frames_scored": nscored, "cutoff_nm": cutoff_nm,
    }


# --------------------------------------------------------------------------- #
# 设计静态界面 (designed static interface) —— 镜像 static_interface_contacts.py
# --------------------------------------------------------------------------- #
def static_interface_residues(pdb, cutoff_nm=0.45):
    """在装配前的原子级静态三聚体上算设计界面 (designed interface on the pre-membrane atomistic trimer).

    逻辑与 analysis_common/script/static_interface_contacts.py 完全一致 (mirrors that canonical script):
    每个残基三链最小重原子距离的均值 <= cutoff 即 in_contact。返回 dict:
    {'resids','resnames','mean_min_dist_nm','in_contact'(bool array)}。用作 CG 自组装界面的验伪基准。
    """
    u = mda.Universe(str(pdb))
    chains = {c: u.select_atoms(f"chainID {c}") for c in ("A", "B", "C")}
    for c, sel in chains.items():
        if len(sel) == 0:
            raise RuntimeError(f"static PDB chain {c}: no atoms (check chainID column in {pdb})")
    nres = {c: len(sel.residues) for c, sel in chains.items()}
    if len(set(nres.values())) != 1:
        raise RuntimeError(f"static PDB chains have different residue counts: {nres}")
    n = nres["A"]

    resids, resnames, mean_d, in_contact = [], [], [], []
    for lr in range(1, n + 1):
        per_chain = []
        rname = None
        for c in ("A", "B", "C"):
            ra = chains[c].residues[lr - 1].atoms
            rname = ra.resnames[0]
            others = [x for x in ("A", "B", "C") if x != c]
            oa = chains[others[0]].atoms + chains[others[1]].atoms
            per_chain.append(distance_array(ra.positions, oa.positions).min() / 10.0)
        md = float(np.mean(per_chain))
        resids.append(lr)
        resnames.append(rname)
        mean_d.append(md)
        in_contact.append(md <= cutoff_nm)
    return {
        "resids": np.array(resids, int), "resnames": resnames,
        "mean_min_dist_nm": np.array(mean_d, float), "in_contact": np.array(in_contact, bool),
    }


def falsify_interface(cg_occ_mean, resids, static_in_contact, occ_threshold=0.5):
    """CG 自组装界面 vs 设计界面 的验伪指标 (falsification metrics: CG interface vs designed interface).

    cg_occ_mean: (nres,) 三链平均占据率; static_in_contact: (nres,) bool 设计界面。
    CG 界面残基 = 占据率 >= occ_threshold。返回 recovery / precision / jaccard + 两个集合。

    解读 (interpretation): recovery 高 = 设计界面确实被自组装复现 (designed interface is recovered);
    jaccard 低但 CG 界面很大 = MARTINI 非特异过黏,组了个跟设计不一样的界面 (non-specific over-aggregation,
    a falsification red flag)。
    """
    cg_set = set(int(r) for r, o in zip(resids, cg_occ_mean) if o >= occ_threshold)
    st_set = set(int(r) for r, c in zip(resids, static_in_contact) if c)
    inter = cg_set & st_set
    union = cg_set | st_set
    recovery = len(inter) / len(st_set) if st_set else float("nan")     # 设计界面被复现的比例
    precision = len(inter) / len(cg_set) if cg_set else float("nan")    # CG 界面里属于设计界面的比例
    jaccard = len(inter) / len(union) if union else float("nan")
    return {
        "cg_interface": sorted(cg_set), "static_interface": sorted(st_set),
        "recovered": sorted(inter), "recovery": recovery, "precision": precision,
        "jaccard": jaccard, "n_cg": len(cg_set), "n_static": len(st_set),
    }


# --------------------------------------------------------------------------- #
# 小工具 (small helpers) —— 与稳定性 notebook 同款,保持风格一致
# --------------------------------------------------------------------------- #
def rolling_mean(values, window):
    """居中滑动平均,输出与输入等长、边缘不缺 (centered moving average, edge-safe, length-preserving).

    与 analysis_common 的 TN_stability_analysis 里同名函数一致 (same as the stability notebooks').
    """
    values = np.asarray(values, dtype=float)
    n = len(values)
    if n == 0:
        return values
    half = window // 2
    out = np.empty(n)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = values[lo:hi].mean()
    return out


def discover_replicas(prod_root, variant):
    """列出某变体下已经有 prod.xtc 的重复 (list replicas of a variant that already have prod.xtc).

    返回 [(rep_name, tpr_path, xtc_path), ...],按 rep 名排序;缺 xtc 的重复跳过 (skips reps with no xtc),
    这样 notebook 在生产还没全跑完时也能先跑分析 (so analysis runs even on an in-progress campaign).
    """
    prod_root = Path(prod_root)
    vdir = prod_root / variant
    out = []
    if not vdir.is_dir():
        return out
    for rep in sorted(p.name for p in vdir.iterdir() if p.is_dir() and p.name.startswith("rep")):
        tpr = vdir / rep / "prod.tpr"
        xtc = vdir / rep / "prod.xtc"
        if tpr.exists() and xtc.exists():
            out.append((rep, tpr, xtc))
    return out
