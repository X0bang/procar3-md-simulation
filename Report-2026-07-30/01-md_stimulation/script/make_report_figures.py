#!/usr/bin/env python3
"""
生成 Report-2026-07-30/01-md_stimulation 的全部图片。
Generate every figure for the 01-md_stimulation stage report.

只读取已经算好的原始数据（trimerN/analysis/*.xvg|csv、静态界面 csv、dgpred/AlphaFold 汇总表），
不重跑任何 GROMACS —— 因此随时可以安全重跑。
Reads only already-computed raw data; never re-runs GROMACS, so it is safe to re-run at any time.

用法 / Usage:
    ~/.conda/envs/md_env/bin/python3 script/make_report_figures.py
"""
from __future__ import annotations

import glob
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager


# ---------------------------------------------------------------------------
# 路径解析：向上找 .procar3-root 标记 / Portable project-root resolution
# ---------------------------------------------------------------------------
def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".procar3-root").exists():
            return p
    raise RuntimeError("Could not locate proCAR3_v1 project root (.procar3-root marker not found)")


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = _find_project_root(SCRIPT_DIR)
REPORT_DIR = SCRIPT_DIR.parent
IMG_DIR = REPORT_DIR / "images"
TAB_DIR = REPORT_DIR / "tables"
MD_DIR = PROJECT_ROOT / "01-md_stimulation"
COMMON = MD_DIR / "analysis_common"
IMG_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)

SYSTEMS = ["T1", "T2", "T3", "T4"]
NRES = {"T1": 29, "T2": 30, "T3": 30, "T4": 31}
TRIMER_DIR = {s: MD_DIR / f"trimer{i}" for i, s in enumerate(SYSTEMS, start=1)}
CHAINS = ["chA", "chB", "chC"]

# 共享配色 + 字体回退 / shared palette + font fallback
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
COLOR = dict(zip(SYSTEMS, PALETTE[:4]))
_available = {f.name for f in font_manager.fontManager.ttflist}
for _cand in ["Arial", "Liberation Sans", "DejaVu Sans"]:
    if _cand in _available:
        plt.rcParams["font.family"] = _cand
        break
plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 150, "axes.grid": True,
                     "grid.alpha": 0.25, "axes.axisbelow": True, "font.size": 10})

WIN = 50  # 5 ns 居中滚动平均 / 5 ns centred rolling mean (100 ps per frame)


def rolling_mean(y: np.ndarray, window: int = WIN) -> np.ndarray:
    """居中滚动平均 / centred rolling mean, NaN-padded at both ends."""
    return pd.Series(y).rolling(window, center=True, min_periods=window).mean().to_numpy()


def read_xvg(path: Path) -> np.ndarray:
    rows = []
    with open(path) as fh:
        for line in fh:
            if line[0] in "#@":
                continue
            parts = line.split()
            if parts:
                rows.append([float(v) for v in parts])
    return np.asarray(rows)


def static_csv(system: str) -> pd.DataFrame:
    n = system[1]
    hits = glob.glob(str(PROJECT_ROOT / "CHARRM-GUI-v2" / f"charmm-gui-proCAR_T{n}-*"
                         / "analysis" / "static_interface_contacts.csv"))
    if not hits:
        raise FileNotFoundError(f"static_interface_contacts.csv missing for {system}")
    return pd.read_csv(hits[0])


def save(fig, name: str) -> None:
    out = IMG_DIR / name
    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {out.relative_to(REPORT_DIR)}")


def timeseries_figure(getter, ylabel: str, title: str, name: str, ycol: int = 1):
    """四体系叠在一张图：细淡原始线 + 粗滚动平均线 / 4 systems, raw thin + bold rolling mean."""
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for s in SYSTEMS:
        data = getter(s)
        t_ns = data[:, 0] / 1000.0
        y = data[:, ycol]
        ax.plot(t_ns, y, color=COLOR[s], alpha=0.3, linewidth=0.8)
        ax.plot(t_ns, rolling_mean(y), color=COLOR[s], linewidth=2, label=s)
    ax.set_xlabel("Time / ns")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(title="System", frameon=True)
    save(fig, name)


# ---------------------------------------------------------------------------
print("[1-4] 整体稳定性时间序列 / whole-complex time series")
timeseries_figure(lambda s: read_xvg(TRIMER_DIR[s] / "analysis" / "rmsd_total.xvg"),
                  "Backbone RMSD / nm", "Backbone RMSD", "fig01_backbone_rmsd.png")
timeseries_figure(lambda s: read_xvg(TRIMER_DIR[s] / "analysis" / "gyrate_total.xvg"),
                  "Radius of gyration / nm", "Radius of gyration", "fig02_radius_of_gyration.png")
timeseries_figure(lambda s: read_xvg(TRIMER_DIR[s] / "analysis" / "sasa_buried.xvg"),
                  "Buried SASA / nm$^2$", "Buried interface area", "fig03_buried_interface_area.png")


def _angle(s):
    df = pd.read_csv(TRIMER_DIR[s] / "analysis" / "helix_crossing_angle.csv")
    return df[["time_ps", "angle_mean_deg"]].to_numpy()


timeseries_figure(_angle, "Mean pairwise crossing angle / degree",
                  "Helix crossing angle", "fig04_helix_crossing_angle.png")

# ---------------------------------------------------------------------------
print("[5] 逐残基 RMSF，界面残基标出 / per-residue RMSF with interface residues marked")
fig, axes = plt.subplots(2, 2, figsize=(10.5, 6.6), sharex=False)
for ax, s in zip(axes.ravel(), SYSTEMS):
    iface = static_csv(s).query("in_contact")["resid"].tolist()
    for r in iface:
        ax.axvspan(r - 0.45, r + 0.45, color="#F8AC8C", alpha=0.35, lw=0)
    for ch, c in zip(CHAINS, [PALETTE[0], PALETTE[1], PALETTE[3]]):
        d = read_xvg(TRIMER_DIR[s] / "analysis" / f"rmsf_{ch}.xvg")
        ax.plot(d[:, 0], d[:, 1], color=c, linewidth=1.4, marker="o", markersize=2.5, label=ch)
    ax.set_title(f"{s} per-residue RMSF")
    ax.set_xlabel("Residue index")
    ax.set_ylabel("RMSF / nm")
    ax.legend(fontsize=8, ncol=3)
axes.ravel()[0].annotate("shaded = designed interface residue", xy=(0.30, 0.03),
                         xycoords="axes fraction", fontsize=8, color="#B35B2A")
save(fig, "fig05_per_residue_rmsf.png")

# ---------------------------------------------------------------------------
print("[6] 静态界面判定 / static interface determination")
rows = []
for s in SYSTEMS:
    df = static_csv(s)
    hit = df.query("in_contact")
    spread = (df[["min_dist_chA_nm", "min_dist_chB_nm", "min_dist_chC_nm"]].max(axis=1)
              - df[["min_dist_chA_nm", "min_dist_chB_nm", "min_dist_chC_nm"]].min(axis=1))
    rows.append({"system": s, "n_interface": len(hit),
                 "frac_of_chain": len(hit) / NRES[s],
                 "min_contact_dist_nm": hit["mean_min_dist_nm"].min(),
                 "median_contact_dist_nm": hit["mean_min_dist_nm"].median(),
                 "c3_spread_nm": spread.max()})
static_tab = pd.DataFrame(rows)
static_tab.to_csv(TAB_DIR / "static_interface_summary.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8))
x = np.arange(4)
axes[0].bar(x, static_tab["n_interface"], color=[COLOR[s] for s in SYSTEMS])
for i, (n, f) in enumerate(zip(static_tab["n_interface"], static_tab["frac_of_chain"])):
    axes[0].text(i, n + 0.3, f"{n}\n{f:.0%}", ha="center", fontsize=8)
axes[0].set_ylabel("Interface residues per chain")
axes[0].set_title("Interface size")
axes[0].set_ylim(0, static_tab["n_interface"].max() * 1.25)

for i, s in enumerate(SYSTEMS):
    d = static_csv(s).query("in_contact")["mean_min_dist_nm"]
    axes[1].scatter(np.full(len(d), i) + np.random.default_rng(0).normal(0, 0.055, len(d)),
                    d, color=COLOR[s], s=26, alpha=0.85, edgecolor="white", linewidth=0.4)
    axes[1].hlines(d.median(), i - 0.3, i + 0.3, color="black", linewidth=1.6)
axes[1].axhline(0.40, color="#C82423", linestyle="--", linewidth=1.2)
axes[1].set_ylim(top=0.412)
axes[1].text(3.42, 0.408, "0.40 nm cutoff", color="#C82423", fontsize=8, ha="right", va="top")
axes[1].set_ylabel("Closest heavy-atom distance / nm")
axes[1].set_title("Contact tightness")

axes[2].bar(x, static_tab["c3_spread_nm"] * 1e4, color=[COLOR[s] for s in SYSTEMS])
axes[2].set_ylabel(r"Max chain-to-chain spread / $10^{-4}$ nm")
axes[2].set_title("C3 symmetry check")

for ax in axes:
    ax.set_xticks(x)
    ax.set_xticklabels(SYSTEMS)
save(fig, "fig06_static_interface_residues.png")

# ---------------------------------------------------------------------------
print("[7-8] 动态接触占有率 / contact occupancy from the 500 ns trajectories")
occ = {s: pd.read_csv(TRIMER_DIR[s] / "analysis" / "interface_dynamics_summary.csv") for s in SYSTEMS}

fig, axes = plt.subplots(2, 2, figsize=(11, 7.2))
handles = None
for ax, s in zip(axes.ravel(), SYSTEMS):
    df = occ[s]
    piv = df.pivot_table(index="resid", columns="chain", values="late_occupancy")
    resids = piv.index.to_numpy()
    xs = np.arange(len(resids))
    w = 0.27
    for k, (ch, c) in enumerate(zip(CHAINS, [PALETTE[0], PALETTE[1], PALETTE[3]])):
        if ch in piv:
            vals = piv[ch].to_numpy()
            ax.bar(xs + (k - 1) * w, vals, width=w, color=c, label=ch)
            # 占有率为 0 的格子用叉号标出,否则柱高为零看不见
            # mark zero-occupancy cells; a zero-height bar would otherwise be invisible
            zero = np.where(np.nan_to_num(vals) < 0.01)[0]
            ax.scatter(xs[zero] + (k - 1) * w, np.full(len(zero), 0.028), marker="x",
                       color=c, s=22, linewidth=1.4, zorder=5)
    ax.axhline(df["late_occupancy"].mean(), color="black", linestyle=":", linewidth=1.3)
    ax.set_xticks(xs)
    ax.set_xticklabels(resids, fontsize=7)
    ax.set_ylim(0, 1.08)
    ax.set_xlabel("Residue index")
    ax.set_ylabel("Late-window occupancy")
    n_lost = int(df["lost"].sum())
    ax.set_title(f"{s} late occupancy, mean {df['late_occupancy'].mean():.3f}, lost {n_lost}")
    handles = ax.get_legend_handles_labels()
fig.legend(*handles, loc="upper center", ncol=3, frameon=False, fontsize=9,
           bbox_to_anchor=(0.5, 1.04), title="Chain, x marks zero occupancy")
save(fig, "fig07_contact_occupancy_per_residue.png")

fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
w = 0.36
early = [occ[s]["early_occupancy"].mean() for s in SYSTEMS]
late = [occ[s]["late_occupancy"].mean() for s in SYSTEMS]
axes[0].bar(x - w / 2, early, width=w, color=PALETTE[1], label="0-100 ns")
axes[0].bar(x + w / 2, late, width=w, color=PALETTE[0], label="400-500 ns")
for i, (e, l) in enumerate(zip(early, late)):
    axes[0].text(i - w / 2, e + 0.015, f"{e:.3f}", ha="center", fontsize=8)
    axes[0].text(i + w / 2, l + 0.015, f"{l:.3f}", ha="center", fontsize=8)
axes[0].set_ylim(0, 1.05)
axes[0].set_ylabel("Mean contact occupancy")
axes[0].set_title("Occupancy early versus late")
axes[0].legend(title="Window", fontsize=8)

for i, s in enumerate(SYSTEMS):
    d = occ[s]["late_occupancy"].to_numpy()
    parts = axes[1].violinplot([d], positions=[i], widths=0.7, showmedians=True)
    for pc in parts["bodies"]:
        pc.set_facecolor(COLOR[s])
        pc.set_alpha(0.6)
    for key in ("cbars", "cmins", "cmaxes", "cmedians"):
        parts[key].set_color("black")
        parts[key].set_linewidth(1.1)
axes[1].axhline(0.2, color="#C82423", linestyle="--", linewidth=1.1)
axes[1].text(3.45, 0.21, "lost-contact level", color="#C82423", fontsize=8, ha="right")
axes[1].set_ylim(0, 1.05)
axes[1].set_ylabel("Late-window occupancy")
axes[1].set_title("Occupancy distribution")

# 第三格:三条链各自的晚期均值 —— 检查 C3 对称性在 500 ns 之后还剩多少
# third panel: per-chain late-window means, i.e. how much C3 symmetry survives 500 ns
per_chain = pd.DataFrame({s: occ[s].groupby("chain")["late_occupancy"].mean() for s in SYSTEMS})
per_chain.to_csv(TAB_DIR / "per_chain_late_occupancy.csv")
wc = 0.26
for k, (ch, c) in enumerate(zip(CHAINS, [PALETTE[0], PALETTE[1], PALETTE[3]])):
    axes[2].bar(x + (k - 1) * wc, per_chain.loc[ch, SYSTEMS], width=wc, color=c, label=ch)
spread = (per_chain.max() - per_chain.min())[SYSTEMS]
for i, s in enumerate(SYSTEMS):
    axes[2].text(i, 1.0, f"spread\n{spread[s]:.3f}", ha="center", fontsize=7.5)
axes[2].set_ylim(0, 1.16)
axes[2].set_ylabel("Late-window occupancy")
axes[2].set_title("Per-chain symmetry")
axes[2].legend(fontsize=8, ncol=3, loc="lower right")

for ax in axes:
    ax.set_xticks(x)
    ax.set_xticklabels(SYSTEMS)
save(fig, "fig08_contact_occupancy_summary.png")

# ---------------------------------------------------------------------------
print("[9] 界面 vs 非界面 RMSF 交叉验证 / interface versus non-interface RMSF")
rmsf_rows = []
for s in SYSTEMS:
    iface = set(static_csv(s).query("in_contact")["resid"].tolist())
    vals_i, vals_n = [], []
    for ch in CHAINS:
        d = read_xvg(TRIMER_DIR[s] / "analysis" / f"rmsf_{ch}.xvg")
        for resid, val in d:
            (vals_i if int(resid) in iface else vals_n).append(val)
    rmsf_rows.append({"system": s, "interface_mean_nm": np.mean(vals_i),
                      "interface_sem_nm": np.std(vals_i) / np.sqrt(len(vals_i)),
                      "noninterface_mean_nm": np.mean(vals_n),
                      "noninterface_sem_nm": np.std(vals_n) / np.sqrt(len(vals_n)),
                      "ratio": np.mean(vals_i) / np.mean(vals_n)})
rmsf_tab = pd.DataFrame(rmsf_rows)
rmsf_tab.to_csv(TAB_DIR / "interface_vs_noninterface_rmsf.csv", index=False)

fig, ax = plt.subplots(figsize=(7.0, 4.2))
ax.bar(x - w / 2, rmsf_tab["interface_mean_nm"], width=w, yerr=rmsf_tab["interface_sem_nm"],
       capsize=3, color=PALETTE[0], label="Interface")
ax.bar(x + w / 2, rmsf_tab["noninterface_mean_nm"], width=w, yerr=rmsf_tab["noninterface_sem_nm"],
       capsize=3, color=PALETTE[2], label="Non-interface")
for i, r in enumerate(rmsf_tab["ratio"]):
    ax.text(i, max(rmsf_tab["noninterface_mean_nm"][i], rmsf_tab["interface_mean_nm"][i]) + 0.012,
            f"{r:.2f}x", ha="center", fontsize=8)
ax.set_xticks(x)
ax.set_xticklabels(SYSTEMS)
ax.set_ylabel("Mean RMSF / nm")
ax.set_title("Interface versus non-interface RMSF")
ax.legend(fontsize=9)
save(fig, "fig09_interface_vs_noninterface_rmsf.png")

# ---------------------------------------------------------------------------
print("[10-12] 序列层面与结构预测的正交打分 / orthogonal sequence-level and predictor scores")
dg = pd.read_csv(COMMON / "integrated_analysis" / "infile" / "dgpred_results.csv").set_index("system")
fig, ax = plt.subplots(figsize=(7.0, 4.2))
ax.bar(x - w / 2, dg.loc[SYSTEMS, "dgapp_full_kcal_mol"], width=w, color=PALETTE[0],
       label="Full designed segment")
ax.bar(x + w / 2, dg.loc[SYSTEMS, "dgapp_optimal_kcal_mol"], width=w, color=PALETTE[1],
       label="Optimal subsequence")
for i, s in enumerate(SYSTEMS):
    ax.text(i - w / 2, dg.loc[s, "dgapp_full_kcal_mol"] - 0.25,
            f"{dg.loc[s, 'dgapp_full_kcal_mol']:.2f}", ha="center", fontsize=8)
    ax.text(i + w / 2, dg.loc[s, "dgapp_optimal_kcal_mol"] - 0.25,
            f"{dg.loc[s, 'dgapp_optimal_kcal_mol']:.2f}", ha="center", fontsize=8)
ax.axhline(0, color="black", linewidth=0.8)
ax.set_xticks(x)
ax.set_xticklabels(SYSTEMS)
ax.set_ylabel(r"$\Delta G_{app}$ / kcal mol$^{-1}$")
ax.set_title("Predicted insertion free energy")
ax.annotate("more negative = inserts more readily", xy=(0.02, 0.06), xycoords="axes fraction",
            fontsize=8, color="#555555")
ax.legend(fontsize=9, loc="lower right")
save(fig, "fig10_insertion_free_energy.png")

summ = pd.read_csv(COMMON / "integrated_analysis" / "output" / "tables"
                   / "all_trimers_summary.csv").set_index("system")
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))
axes[0].bar(x, summ.loc[SYSTEMS, "n_polar_residues"], color=[COLOR[s] for s in SYSTEMS])
axes[0].set_ylabel("Polar or charged residues per chain")
axes[0].set_title("Polar residue count")
ang = summ.loc[SYSTEMS, "polar_vs_interface_angle_deg"]
axes[1].bar(x, ang, color=[COLOR[s] for s in SYSTEMS])
for i, a in enumerate(ang):
    axes[1].text(i, a + 3, f"{a:.0f}", ha="center", fontsize=8)
axes[1].axhspan(0, 45, color="#9AC9DB", alpha=0.25, lw=0)
axes[1].axhspan(135, 180, color="#FF8884", alpha=0.25, lw=0)
axes[1].text(3.45, 8, "faces interface, shielded", fontsize=8, color="#2E6B85", ha="right")
axes[1].text(3.45, 170, "faces lipid, exposed", fontsize=8, color="#A6323A", ha="right")
axes[1].set_ylim(0, 185)
axes[1].set_ylabel("Polar patch to interface angle / degree")
axes[1].set_title("Polar patch orientation")
for ax in axes:
    ax.set_xticks(x)
    ax.set_xticklabels(SYSTEMS)
save(fig, "fig11_polar_patch_orientation.png")

iptm = pd.read_csv(COMMON / "alphafold_multimer" / "analysis" / "iptm_summary.csv")
piv = iptm.pivot_table(index="system", columns="state", values="iptm")
fig, ax = plt.subplots(figsize=(7.0, 4.2))
ax.bar(x - w / 2, piv.loc[SYSTEMS, "dimer"], width=w, color=PALETTE[1], label="Dimer")
ax.bar(x + w / 2, piv.loc[SYSTEMS, "trimer"], width=w, color=PALETTE[3], label="Trimer")
for i, s in enumerate(SYSTEMS):
    ax.text(i - w / 2, piv.loc[s, "dimer"] + 0.015, f"{piv.loc[s, 'dimer']:.2f}",
            ha="center", fontsize=8)
    ax.text(i + w / 2, piv.loc[s, "trimer"] + 0.015, f"{piv.loc[s, 'trimer']:.2f}",
            ha="center", fontsize=8)
ax.axhline(0.5, color="#888888", linestyle="--", linewidth=1.0)
ax.text(3.45, 0.515, "low-confidence below 0.5", fontsize=8, color="#666666", ha="right")
ax.set_xticks(x)
ax.set_xticklabels(SYSTEMS)
ax.set_ylim(0, 0.85)
ax.set_ylabel("ipTM of best model")
ax.set_title("AlphaFold multimer ipTM")
ax.legend(fontsize=9)
save(fig, "fig12_alphafold_iptm.png")

# ---------------------------------------------------------------------------
print("[13] 湿实验流式数据 / wet-lab flow cytometry")
# 数据来自 analysis_common/results.md §5（Emma 提供的流式原始表）
# Data from analysis_common/results.md section 5 (flow cytometry provided by the wet lab).
facs = pd.DataFrame({
    "system": SYSTEMS,
    "geo_mean": [3768, 1445, 6456, 2807],
    "pct_of_reference": [8.1, 3.1, 13.9, 6.0],
    "surface_gate_pct": [2.56, 0.050, 15.0, 1.62],
    "tmrm_pos_pct": [74.1, 73.4, 73.1, 65.9],
})
facs.to_csv(TAB_DIR / "wetlab_flow_cytometry.csv", index=False)
PARENT_PCT, PARENT_GATE = 13.8, None

fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.9))
axes[0].bar(x, facs["tmrm_pos_pct"], color=[COLOR[s] for s in SYSTEMS])
axes[0].set_ylim(0, 100)
axes[0].set_ylabel("TMRM positive cells / %")
axes[0].set_title("Protein production")
axes[1].bar(x, facs["surface_gate_pct"], color=[COLOR[s] for s in SYSTEMS])
axes[1].set_yscale("log")
for i, v in enumerate(facs["surface_gate_pct"]):
    axes[1].text(i, v * 1.15, f"{v:g}", ha="center", fontsize=8)
axes[1].set_ylabel("CAR positive cells / %")
axes[1].set_title("Surface trafficking")
axes[2].bar(x, facs["pct_of_reference"], color=[COLOR[s] for s in SYSTEMS])
axes[2].set_ylim(0, 17)
axes[2].axhline(PARENT_PCT, color="#C82423", linestyle="--", linewidth=1.2)
axes[2].text(-0.45, PARENT_PCT + 0.5, "parental proCAR3", color="#C82423", fontsize=8, ha="left")
for i, v in enumerate(facs["pct_of_reference"]):
    axes[2].text(i, v + 0.3, f"{v:g}", ha="center", fontsize=8)
axes[2].set_ylabel("Surface intensity / % of reference")
axes[2].set_title("Surface expression")
for ax in axes:
    ax.set_xticks(x)
    ax.set_xticklabels(SYSTEMS)
save(fig, "fig13_wetlab_expression.png")

# ---------------------------------------------------------------------------
print("[14] 全指标排名总览 / all-metric rank overview")
metrics = pd.DataFrame({
    "Surface expression": facs.set_index("system")["pct_of_reference"],
    "Surface trafficking": facs.set_index("system")["surface_gate_pct"],
    "Insertion drive": -dg.loc[SYSTEMS, "dgapp_full_kcal_mol"],
    "Interface occupancy": [occ[s]["late_occupancy"].mean() for s in SYSTEMS],
    "Buried area": summ.loc[SYSTEMS, "mean_buried_sasa_nm2"],
    "Backbone rigidity": -summ.loc[SYSTEMS, "last_rmsd_nm"],
    "Polar patch shielding": -summ.loc[SYSTEMS, "polar_vs_interface_angle_deg"],
})
metrics.index = SYSTEMS
ranks = metrics.rank(axis=0, ascending=False)  # 1 = 该指标下最好 / 1 = best on that metric
ranks.to_csv(TAB_DIR / "metric_ranks.csv")

fig, ax = plt.subplots(figsize=(8.6, 3.9))
im = ax.imshow(ranks.T.to_numpy(), cmap="RdYlBu_r", vmin=1, vmax=4, aspect="auto")
ax.set_xticks(range(4))
ax.set_xticklabels(SYSTEMS)
ax.set_yticks(range(len(ranks.columns)))
ax.set_yticklabels(ranks.columns, fontsize=9)
for i in range(len(ranks.columns)):
    for j in range(4):
        ax.text(j, i, f"{int(ranks.T.to_numpy()[i, j])}", ha="center", va="center",
                fontsize=10, color="black")
ax.set_title("Rank overview across all metrics")
ax.grid(False)
cbar = fig.colorbar(im, ax=ax, ticks=[1, 2, 3, 4], pad=0.02)
cbar.set_label("Rank, 1 is best", fontsize=9)
save(fig, "fig14_metric_rank_overview.png")

print("\n=== 全部图片已生成 / all figures written to", IMG_DIR, "===")
print(static_tab.to_string(index=False))
print(rmsf_tab.to_string(index=False))
print(ranks.to_string())
