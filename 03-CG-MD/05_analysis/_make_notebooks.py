#!/usr/bin/env python3
"""Generator for the CG-MD 05_analysis notebooks (run once with the jupyterlab env's python).

Builds, via nbformat:
  T{n}/T{n}_assembly_analysis.ipynb   -- one per variant (config cell differs only)
  summary/assembly_summary.ipynb      -- cross-variant roll-up (US-comparable)

Kept in the repo so the notebooks can be regenerated/edited from one source of truth
instead of hand-patching JSON. Not part of the analysis itself.
"""
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from pathlib import Path


def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")


PROJECT_ROOT = _find_project_root(Path(__file__).resolve().parent)
ROOT = PROJECT_ROOT / "03-CG-MD"
A05 = ROOT / "05_analysis"

KERNEL = {"display_name": "md_env", "language": "python", "name": "md_env"}
META = {"kernelspec": KERNEL,
        "language_info": {"name": "python", "pygments_lexer": "ipython3"}}

# variant -> nres per chain (29/30/30/31 convention, same as the whole project)
NRES = {"T1": 29, "T2": 30, "T3": 30, "T4": 31}


# --------------------------------------------------------------------------- #
def config_cell(variant):
    return f'''# ============================================================================
# {variant} 专属配置 (System-specific config for {variant})
# 只有这个 cell 在四个变体之间不同 (this is the ONLY cell that differs across variants)
# ============================================================================
import sys
from pathlib import Path


def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")


PROJECT_ROOT = _find_project_root(Path.cwd().resolve())
NAME = "{variant}"
CG_ROOT = PROJECT_ROOT / "03-CG-MD"
PROD_ROOT = CG_ROOT / "04_production"
NRES_PER_CHAIN = {NRES[variant]}                 # {variant}: 每链残基数 (residues per chain)

# ---- 组装判据参数 (assembly-criterion parameters), 可按需微调 (tunable) ----
CONTACT_CUTOFF_NM = 0.65     # 链间 BB-BB 最小距离低于此值算"接触" (BB-BB min-dist below this = pair in contact)
HOLD_NS = 200.0              # 接触/组装态必须连续维持这么久才算数 (must be sustained this long)
INTERFACE_CUTOFF_NM = 0.60   # 界面残基占据率用的距离阈值 (per-residue interface distance cutoff)
OCC_THRESHOLD = 0.50         # 占据率 >= 此值的残基算 CG 自组装界面残基 (occupancy >= this => CG-interface residue)
ASSEMBLED_WINDOW_NS = 2000.0 # 界面分析只看轨迹最后这段(已组装态) (interface scored over this trailing window)
STATIC_CUTOFF_NM = 0.45      # 设计静态界面的重原子接触阈值 (heavy-atom cutoff for the designed interface)
SMOOTH_NS = 40.0             # 时间序列滑动平均窗口 (rolling-mean window for time series)

# ---- 路径 (paths) ----
sys.path.insert(0, str(CG_ROOT / "05_analysis" / "lib"))
STATIC_PDB = CG_ROOT / "infile" / NAME / "trimer_static.pdb"
OUT_DIR = CG_ROOT / "05_analysis" / NAME
DATA_DIR = OUT_DIR / "data"          # 原始逐帧/逐残基 CSV (raw per-frame / per-residue CSV)
TABLES_DIR = OUT_DIR / "output" / "tables"
IMAGES_DIR = OUT_DIR / "output" / "images"
for d in (DATA_DIR, TABLES_DIR, IMAGES_DIR):
    d.mkdir(parents=True, exist_ok=True)

print(f"[{{NAME}}] nres/chain={{NRES_PER_CHAIN}}  static PDB exists={{STATIC_PDB.exists()}}")
print(f"[{{NAME}}] outputs -> {{OUT_DIR}}")'''


IMPORTS_CELL = '''import warnings
warnings.filterwarnings("ignore")           # MDAnalysis 对 CG/tpr 常有无害的解析告警 (silence harmless CG-tpr warnings)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

import cg_assembly as cg                     # 05_analysis/lib/cg_assembly.py

# ---- 字体:装了 Arial 才用,否则 Liberation Sans,避免每次画图弹字体告警 ----
# (use Arial only if actually installed, else fall back; matplotlib text stays English-only)
_installed = {f.name for f in fm.fontManager.ttflist}
_family = [n for n in ["Arial", "Liberation Sans", "DejaVu Sans"] if n in _installed] or ["DejaVu Sans"]
plt.rcParams["font.family"] = _family
plt.rcParams["font.size"] = 11
plt.rcParams["axes.unicode_minus"] = False

# 项目统一配色,按列表顺序用 (shared project palette, applied in list order)
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
rolling_mean = cg.rolling_mean              # 与稳定性 notebook 同款滑动平均 (same helper)'''


LOAD_CELL = '''# 发现该变体已有 prod.xtc 的重复(生产没跑完也能先分析) (discover replicas with a prod.xtc; ok mid-campaign)
replicas = cg.discover_replicas(PROD_ROOT, NAME)
print(f"[{NAME}] replicas with trajectory: {[r[0] for r in replicas]}")
assert replicas, f"{NAME}: no prod.xtc found under {PROD_ROOT/NAME} yet"

# 逐重复载入 + 算链间 BB 最小距离 + 判定组装 (load each replica, compute BB min-dist, classify assembly)
systems, mindist, results = {}, {}, {}
for rep, tpr, xtc in replicas:
    try:
        s = cg.load_cg_system(tpr, xtc, PROD_ROOT / NAME / rep / "index.ndx")
    except Exception as e:                   # 活动轨迹偶尔末帧截断,跳过并提示 (skip a rep that fails to load)
        print(f"  [{rep}] load failed ({e}); skip — 生产结束后重跑 (re-run once this rep is done)")
        continue
    SMOOTH_WINDOW = max(1, int(round(SMOOTH_NS / (s.frame_dt_ns or 0.8))))
    t, d = cg.interchain_bb_mindist(s)       # 全轨迹(快) (whole trajectory; fast)
    res = cg.detect_assembly(t, d, cutoff_nm=CONTACT_CUTOFF_NM, hold_ns=HOLD_NS)
    systems[rep], mindist[rep], results[rep] = s, (t, d), res
    print(f"  [{rep}] {s.n_frames} frames, {t[-1]:.0f} ns | final={res.final_state} "
          f"dimer_fpt={res.dimer_fpt_ns} trimer_fpt={res.trimer_fpt_ns} "
          f"frac_trimer={res.frac_trimer:.2f}")
print("SMOOTH_WINDOW (frames) =", SMOOTH_WINDOW)'''


MINDIST_PLOT_CELL = '''# ---- 每个重复:三条链两两 BB 最小距离时间序列 (per replica: 3 pair BB min-dist time series) ----
# 约定:原始逐帧数据浅色细线做背景 + 滑动平均粗线突出趋势 (raw thin bg line + bold rolling-mean overlay)
reps_ok = list(results.keys())
ncol = 2
nrow = int(np.ceil(len(reps_ok) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(12, 3.4 * nrow), squeeze=False)
for ax in axes.flat:
    ax.set_visible(False)
for k, rep in enumerate(reps_ok):
    ax = axes.flat[k]; ax.set_visible(True)
    t, d = mindist[rep]
    for j, pl in enumerate(cg.PAIR_LABELS):
        ax.plot(t, d[:, j], color=PALETTE[j], alpha=0.3, linewidth=0.8)
        ax.plot(t, rolling_mean(d[:, j], SMOOTH_WINDOW), color=PALETTE[j], linewidth=2, label=pl)
    ax.axhline(CONTACT_CUTOFF_NM, color="gray", linestyle="--", linewidth=1)
    ft = results[rep].trimer_fpt_ns
    if ft is not None:
        ax.axvline(ft, color=PALETTE[3], linestyle=":", linewidth=1.5)
    ax.set_title(f"{NAME} {rep} — inter-chain BB min distance")
    ax.set_xlabel("Time (ns)"); ax.set_ylabel("Min distance (nm)")
    ax.legend(title="chain pair", fontsize=9)
fig.tight_layout()
fig.savefig(IMAGES_DIR / "interchain_bb_mindist.png", dpi=150, bbox_inches="tight")
plt.show(); plt.close(fig)
print(f"[{NAME}] saved -> {IMAGES_DIR/'interchain_bb_mindist.png'}")'''


STATE_PLOT_CELL = '''# ---- 组装态随时间:1=单体 2=二聚体 3=三聚体 (assembly state over time: 1/2/3 = monomer/dimer/trimer) ----
# 组装坐标 = 三对距离的最大值,全部 < cutoff 即闭合三聚体 (assembly coord = max pair dist; all<cutoff => closed trimer)
fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
for k, rep in enumerate(reps_ok):
    t, d = mindist[rep]
    res = results[rep]
    axes[0].plot(t, rolling_mean(d.max(axis=1), SMOOTH_WINDOW),
                 color=PALETTE[k % len(PALETTE)], linewidth=2, label=rep)
    axes[1].plot(t, res.cluster_size, color=PALETTE[k % len(PALETTE)], linewidth=1.5,
                 drawstyle="steps-post", label=rep)
axes[0].axhline(CONTACT_CUTOFF_NM, color="gray", linestyle="--", linewidth=1)
axes[0].set_ylabel("Max pair min-dist (nm)")
axes[0].set_title(f"{NAME} — assembly progress (max of 3 pair distances)")
axes[0].legend(fontsize=9, ncol=len(reps_ok))
axes[1].set_yticks([1, 2, 3]); axes[1].set_yticklabels(["monomers", "dimer", "trimer"])
axes[1].set_ylabel("Largest cluster"); axes[1].set_xlabel("Time (ns)")
axes[1].set_title(f"{NAME} — assembly state (sustained {HOLD_NS:.0f} ns)")
fig.tight_layout()
fig.savefig(IMAGES_DIR / "assembly_state.png", dpi=150, bbox_inches="tight")
plt.show(); plt.close(fig)

# 存每个重复的逐帧原始数据 (save per-replica raw per-frame CSV) -> data/
for rep in reps_ok:
    t, d = mindist[rep]; res = results[rep]
    pd.DataFrame({
        "time_ns": t, "dist_AB_nm": d[:, 0], "dist_AC_nm": d[:, 1], "dist_BC_nm": d[:, 2],
        "cluster_size": res.cluster_size, "closed_trimer": res.closed_trimer.astype(int),
    }).to_csv(DATA_DIR / f"mindist_{rep}.csv", index=False)
print(f"[{NAME}] per-frame CSVs saved -> {DATA_DIR}")'''


SUMMARY_TABLE_CELL = '''# ---- 变体级汇总:组装概率 + first-passage (variant-level: assembly probability + first-passage) ----
rows = []
for rep in reps_ok:
    r = results[rep]
    rows.append({
        "replica": rep, "final_state": r.final_state,
        "dimer_fpt_ns": r.dimer_fpt_ns, "trimer_fpt_ns": r.trimer_fpt_ns,
        "frac_dimer": round(r.frac_dimer, 3), "frac_trimer": round(r.frac_trimer, 3),
        "sim_length_ns": round(float(mindist[rep][0][-1]), 1),
    })
per_rep = pd.DataFrame(rows)

n = len(per_rep)
n_trimer = int((per_rep.final_state == "trimer").sum())
n_dimer_plus = int(per_rep.final_state.isin(["dimer", "trimer"]).sum())
trimer_fpts = per_rep.trimer_fpt_ns.dropna()
variant_summary = {
    "variant": NAME, "n_replicas": n,
    "p_assemble_trimer": round(n_trimer / n, 3) if n else float("nan"),
    "p_assemble_any": round(n_dimer_plus / n, 3) if n else float("nan"),
    "mean_trimer_fpt_ns": round(float(trimer_fpts.mean()), 1) if len(trimer_fpts) else None,
    "median_trimer_fpt_ns": round(float(trimer_fpts.median()), 1) if len(trimer_fpts) else None,
    "n_reached_trimer": n_trimer,
}
per_rep.to_csv(TABLES_DIR / "assembly_per_replica.csv", index=False)
pd.DataFrame([variant_summary]).to_csv(TABLES_DIR / "assembly_summary.csv", index=False)
print(f"[{NAME}] tables saved -> {TABLES_DIR}")
display(per_rep)
print("变体汇总 (variant summary):", variant_summary)'''


INTERFACE_CELL = '''# ---- 界面验伪:自组装界面 vs 设计静态界面 (interface falsification: self-assembled vs designed) ----
# 设计界面:装配前原子级静态三聚体上算一次 (designed interface: computed once on the pre-membrane atomistic trimer)
static = cg.static_interface_residues(STATIC_PDB, cutoff_nm=STATIC_CUTOFF_NM)
print(f"[{NAME}] designed interface: {int(static['in_contact'].sum())}/{len(static['resids'])} residues "
      f"(cutoff {STATIC_CUTOFF_NM} nm)")

# 自组装界面:只统计已组装重复的最后 ASSEMBLED_WINDOW_NS,逐残基占据率 (assembled reps, trailing window)
assembled = [rep for rep in reps_ok if results[rep].final_state in ("dimer", "trimer")]
occ_list = []
for rep in assembled:
    s = systems[rep]
    win = max(1, int(round(ASSEMBLED_WINDOW_NS / (s.frame_dt_ns or 0.8))))
    step = max(1, win // 800)                  # 抽帧,封顶 ~800 帧 (stride to cap ~800 scored frames)
    occ = cg.per_residue_interface_occupancy(s, window_frames=win, cutoff_nm=INTERFACE_CUTOFF_NM, step=step)
    occ_list.append(occ["occ_mean"])
    print(f"  [{rep}] scored {occ['n_frames_scored']} frames over last {ASSEMBLED_WINDOW_NS:.0f} ns")

if occ_list:
    cg_occ_mean = np.mean(occ_list, axis=0)    # 跨已组装重复平均 (mean over assembled replicas)
    resids = static["resids"]
    fals = cg.falsify_interface(cg_occ_mean, resids, static["in_contact"], occ_threshold=OCC_THRESHOLD)

    # 逐残基占据率条形图 + 设计界面残基标注 (per-residue occupancy bar + designed-interface markers)
    fig, ax = plt.subplots(figsize=(11, 4.2))
    colors = [PALETTE[3] if ic else PALETTE[0] for ic in static["in_contact"]]
    ax.bar(resids, cg_occ_mean, color=colors, width=0.8)
    ax.axhline(OCC_THRESHOLD, color="gray", linestyle="--", linewidth=1)
    ax.set_xlabel("Residue"); ax.set_ylabel("CG interface occupancy")
    ax.set_title(f"{NAME} — self-assembled interface occupancy "
                 f"(red = designed-interface residue; dashed = threshold)")
    ax.set_ylim(0, 1.02)
    fig.tight_layout()
    fig.savefig(IMAGES_DIR / "interface_falsification.png", dpi=150, bbox_inches="tight")
    plt.show(); plt.close(fig)

    # 逐残基表 + 验伪指标 (per-residue table + falsification metrics)
    pd.DataFrame({
        "resid": resids, "resname": static["resnames"],
        "cg_occupancy": np.round(cg_occ_mean, 3),
        "designed_interface": static["in_contact"].astype(int),
        "static_mean_min_dist_nm": np.round(static["mean_min_dist_nm"], 3),
    }).to_csv(TABLES_DIR / "interface_per_residue.csv", index=False)
    pd.DataFrame([{
        "variant": NAME, "n_assembled_reps": len(assembled),
        "n_designed": fals["n_static"], "n_cg_interface": fals["n_cg"],
        "recovery": round(fals["recovery"], 3), "precision": round(fals["precision"], 3),
        "jaccard": round(fals["jaccard"], 3),
    }]).to_csv(TABLES_DIR / "interface_falsification.csv", index=False)

    print(f"[{NAME}] interface recovery={fals['recovery']:.2f}  precision={fals['precision']:.2f}  "
          f"jaccard={fals['jaccard']:.2f}")
    print("  recovery 高 = 设计界面被自组装复现;jaccard 低而 CG 界面很大 = MARTINI 非特异过黏(验伪红旗)")
    print("  (high recovery => designed interface reproduced; low jaccard + large CG set => non-specific over-aggregation)")
else:
    print(f"[{NAME}] 还没有重复组装成 dimer/trimer,界面验伪暂缓 (no assembled replica yet; interface step pending)")'''


def build_variant_nb(variant):
    nb = new_notebook(metadata=META)
    nb.cells = [
        new_markdown_cell(
            f"# {variant} — CG-MD 自发组装分析 (self-assembly analysis)\n\n"
            f"**问题 (question):** 三条各自插入膜的 {variant} TM 螺旋能否自发组装成三聚体、多快、多稳?\n\n"
            "**流程 (pipeline):**\n"
            "1. 链间 **BB 骨架珠最小镜像距离** 时间序列 (inter-chain BB-bead min-image distance)\n"
            "2. 组装判据 = 阈值 + 持续时间;分级 **二聚体→三聚体** (sustained cutoff; staged dimer→trimer)\n"
            "3. **组装概率 / first-passage time** (assembly probability / first-passage)\n"
            "4. **界面验伪** — 自组装界面 vs 设计静态界面,剔除 MARTINI 非特异过黏假阳性 "
            "(interface falsification against the designed interface)\n\n"
            "> 核心计算在 `05_analysis/lib/cg_assembly.py`,本 notebook 只做调用+可视化。"
            "生产没跑完也能先跑(自动跳过还没 prod.xtc 的重复)。用 **md_env** kernel。"),
        new_code_cell(config_cell(variant)),
        new_code_cell(IMPORTS_CELL),
        new_markdown_cell("## 1. 载入 + 链间 BB 最小距离 + 组装判定\n"
                          "Load replicas, compute inter-chain BB min-distance, classify assembly."),
        new_code_cell(LOAD_CELL),
        new_code_cell(MINDIST_PLOT_CELL),
        new_markdown_cell("## 2. 组装态随时间 (assembly state over time)\n"
                          "上:组装进度(三对距离的最大值);下:最大连通簇 = 单体/二聚体/三聚体。"),
        new_code_cell(STATE_PLOT_CELL),
        new_markdown_cell("## 3. 组装概率 & first-passage (assembly probability & first-passage)"),
        new_code_cell(SUMMARY_TABLE_CELL),
        new_markdown_cell("## 4. 界面验伪 (interface falsification)\n"
                          "自组装出来的界面残基,是否复现设计的静态界面?低复现率 + 大而弥散的 CG 界面 "
                          "= MARTINI 蛋白-蛋白过黏的非特异聚集,需要警惕。"),
        new_code_cell(INTERFACE_CELL),
        new_markdown_cell("---\n**下一步 (next):** 四个变体各自跑完本 notebook 后,"
                          "运行 `summary/assembly_summary.ipynb` 做跨变体汇总,与 `umbrella_sampling` 的 ΔG 并列比较。"),
    ]
    return nb


# --------------------------------------------------------------------------- #
SUMMARY_CONFIG = '''import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm


def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")


PROJECT_ROOT = _find_project_root(Path.cwd().resolve())
CG_ROOT = PROJECT_ROOT / "03-CG-MD"
A05 = CG_ROOT / "05_analysis"
VARIANTS = ["T1", "T2", "T3", "T4"]          # 只汇总已经算过的 (only variants with computed tables get included)
SUMMARY_DIR = A05 / "summary"
SUMMARY_DIR.mkdir(parents=True, exist_ok=True)

_installed = {f.name for f in fm.fontManager.ttflist}
_family = [n for n in ["Arial", "Liberation Sans", "DejaVu Sans"] if n in _installed] or ["DejaVu Sans"]
plt.rcParams["font.family"] = _family
plt.rcParams["font.size"] = 11
plt.rcParams["axes.unicode_minus"] = False
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]'''

SUMMARY_COLLECT = '''# 收集每个变体已算好的表(per-variant notebook 产出),没有就跳过 (collect per-variant tables; skip missing)
summ_rows, iface_rows = [], []
for v in VARIANTS:
    sfile = A05 / v / "output" / "tables" / "assembly_summary.csv"
    ifile = A05 / v / "output" / "tables" / "interface_falsification.csv"
    if sfile.exists():
        summ_rows.append(pd.read_csv(sfile).iloc[0].to_dict())
    if ifile.exists():
        iface_rows.append(pd.read_csv(ifile).iloc[0].to_dict())

assert summ_rows, "还没有任何变体的 assembly_summary.csv,先跑 T*/T*_assembly_analysis.ipynb"
summary = pd.DataFrame(summ_rows)
iface = pd.DataFrame(iface_rows) if iface_rows else pd.DataFrame()
summary.to_csv(SUMMARY_DIR / "cross_variant_assembly.csv", index=False)
if not iface.empty:
    iface.to_csv(SUMMARY_DIR / "cross_variant_interface.csv", index=False)
print("变体 (variants collected):", list(summary["variant"]))
display(summary)
if not iface.empty:
    display(iface)'''

SUMMARY_PLOT = '''# 跨变体:组装概率 + 中位 first-passage (cross-variant: assembly probability + median first-passage)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
x = np.arange(len(summary))
axes[0].bar(x - 0.2, summary["p_assemble_trimer"], width=0.4, color=PALETTE[0], label="trimer")
axes[0].bar(x + 0.2, summary["p_assemble_any"], width=0.4, color=PALETTE[2], label="dimer+")
axes[0].set_xticks(x); axes[0].set_xticklabels(summary["variant"])
axes[0].set_ylabel("Assembly probability"); axes[0].set_ylim(0, 1.05)
axes[0].set_title("Self-assembly probability by variant"); axes[0].legend()

fpt = summary["median_trimer_fpt_ns"].astype(float)
axes[1].bar(x, fpt, color=PALETTE[3])
axes[1].set_xticks(x); axes[1].set_xticklabels(summary["variant"])
axes[1].set_ylabel("Median trimer first-passage (ns)")
axes[1].set_title("How fast the trimer forms (lower = easier)")
fig.tight_layout()
fig.savefig(SUMMARY_DIR / "cross_variant_assembly.png", dpi=150, bbox_inches="tight")
plt.show(); plt.close(fig)
print(f"saved -> {SUMMARY_DIR/'cross_variant_assembly.png'}")
print("与 umbrella_sampling 的 ΔG 并列解读:CG 组装越容易/越快,应与 US 插入越有利趋势一致。")
print("(read alongside umbrella_sampling ΔG: easier/faster CG assembly should track more favorable US insertion.)")'''


def build_summary_nb():
    nb = new_notebook(metadata=META)
    nb.cells = [
        new_markdown_cell(
            "# CG-MD 自发组装 — 跨变体汇总 (cross-variant summary)\n\n"
            "读取每个变体 notebook 已经算好的表(**不重跑轨迹**),汇总组装概率 / first-passage / 界面验伪,"
            "与 `umbrella_sampling` 的 ΔG 结果并列比较。任何变体只要跑过它自己的 "
            "`T*_assembly_analysis.ipynb` 就会被纳入。用 **md_env** kernel。"),
        new_code_cell(SUMMARY_CONFIG),
        new_markdown_cell("## 1. 收集各变体结果 (collect per-variant tables)"),
        new_code_cell(SUMMARY_COLLECT),
        new_markdown_cell("## 2. 跨变体对比图 (cross-variant comparison)"),
        new_code_cell(SUMMARY_PLOT),
        new_markdown_cell("---\n**与 US 并列 (US-comparable):** 本表进 `summary/`,"
                          "和 `umbrella_sampling` 的 ΔG 表放一起,作为同一组装问题的两种独立方法交叉印证。"),
    ]
    return nb


def main():
    # 变体列表可从命令行传入 (variants from argv), 默认四个都建 (default: all four).
    # 已存在的 notebook 默认**跳过**,避免覆盖掉已经跑出结果的 T2/T3 (skip existing notebooks so an
    # already-executed one isn't clobbered); 要强制重建加 --force (pass --force to regenerate).
    import sys
    force = "--force" in sys.argv
    variants = [a for a in sys.argv[1:] if a in NRES] or ["T1", "T2", "T3", "T4"]
    for v in variants:
        p = A05 / v / f"{v}_assembly_analysis.ipynb"
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.exists() and not force:
            print("skip existing (use --force to overwrite):", p)
            continue
        nbf.write(build_variant_nb(v), str(p))
        print("wrote", p)
    sp = A05 / "summary" / "assembly_summary.ipynb"
    if sp.exists() and not force:
        print("skip existing (use --force to overwrite):", sp)
    else:
        nbf.write(build_summary_nb(), str(sp))
        print("wrote", sp)


if __name__ == "__main__":
    main()
