#!/usr/bin/env python3
"""Staged-report figures for CG-MD self-assembly (2026-07-30).

Reads raw mindist CSVs + polished tables from 05_analysis/, writes PNGs to ./images/.
Follows project plotting conventions: PALETTE in list order, font fallback,
time series = raw thin line (alpha .3, lw .8) + bold centered rolling mean (lw 2),
matplotlib text English-only. Run with the md_env python.
"""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ---- project conventions ----------------------------------------------------
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
for _f in ["Arial", "Liberation Sans", "DejaVu Sans"]:
    if any(_f == f.name for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = _f; break
plt.rcParams["axes.titlesize"] = 11
plt.rcParams["figure.dpi"] = 130

# absolute path to the CG-MD sub-project (this report now lives outside 03-CG-MD/)
CGMD = "/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD"
DATA = os.path.join(CGMD, "05_analysis")
IMG  = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
CUT  = 0.65          # nm, assembly contact cutoff
DT_NS = 0.8          # ns per frame
WIN  = 63            # rolling window (~50 ns)

def load(v, r):
    t, ab, ac, bc, cs = [], [], [], [], []
    with open(os.path.join(DATA, v, "data", f"mindist_rep0{r}.csv")) as f:
        for row in csv.DictReader(f):
            t.append(float(row["time_ns"]))
            ab.append(float(row["dist_AB_nm"])); ac.append(float(row["dist_AC_nm"])); bc.append(float(row["dist_BC_nm"]))
            cs.append(int(row["cluster_size"]))
    mn = [min(a, b, c) for a, b, c in zip(ab, ac, bc)]
    return t, mn, cs

def roll(y, w=WIN):
    import statistics
    n = len(y); half = w // 2; out = []
    for i in range(n):
        lo = max(0, i - half); hi = min(n, i + half + 1)
        out.append(sum(y[lo:hi]) / (hi - lo))
    return out

# =============================================================================
# FIG 1 — inter-chain BB min distance vs time, T2 (top) vs T3 (bottom)
# =============================================================================
fig, axes = plt.subplots(2, 3, figsize=(13, 6.2), sharex=True, sharey=True)
for col, r in enumerate([1, 2, 3]):
    for row, (v, base) in enumerate([("T2", 0), ("T3", 3)]):
        ax = axes[row][col]
        t, mn, cs = load(v, r)
        ax.plot(t, mn, color=PALETTE[base % len(PALETTE)], alpha=0.3, linewidth=0.8)
        ax.plot(t, roll(mn), color=PALETTE[3 if v == "T3" else 0], linewidth=2,
                label="min-dist (50 ns mean)")
        ax.axhline(CUT, color="black", linestyle="--", linewidth=1)
        ax.text(0.97, 0.92, f"cutoff {CUT} nm", transform=ax.transAxes, ha="right",
                va="top", fontsize=8, color="black")
        ax.set_title(f"{v} rep0{r}")
        if col == 0: ax.set_ylabel(f"{v}\ninter-chain BB min dist (nm)")
        if row == 1: ax.set_xlabel("time (ns)")
        ax.set_ylim(0, 8)
fig.suptitle("Inter-chain backbone minimum distance", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(os.path.join(IMG, "fig1_interchain_mindist.png")); plt.close(fig)

# =============================================================================
# FIG 2 — encounter statistics: contact time vs encounter events
# =============================================================================
# recomputed values (verified twice against raw CSVs)
reps = ["rep01", "rep02", "rep03"]
T2_contact = [91.0, 49.0, 39.9]; T2_events = [24, 48, 18]
T3_contact = [6.6, 3.1, 4.9];    T3_events = [191, 130, 168]
import numpy as np
x = np.arange(3); w = 0.36
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6))
a1.bar(x - w/2, T2_contact, w, color=PALETTE[0], label="T2 (assembles)")
a1.bar(x + w/2, T3_contact, w, color=PALETTE[3], label="T3 (no assembly)")
a1.set_ylabel("fraction of frames in contact <0.65 nm (%)")
a1.set_title("Contact time")
a1.set_xticks(x); a1.set_xticklabels(reps); a1.legend()
a2.bar(x - w/2, T2_events, w, color=PALETTE[0], label="T2 (assembles)")
a2.bar(x + w/2, T3_events, w, color=PALETTE[3], label="T3 (no assembly)")
a2.set_ylabel("encounter events (contact entries) per replica")
a2.set_title("Encounter frequency")
a2.set_xticks(x); a2.set_xticklabels(reps); a2.legend()
fig.suptitle("Encounter frequency vs contact time", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(IMG, "fig2_encounter_stats.png")); plt.close(fig)

# =============================================================================
# FIG 3 — assembly staging (largest cluster size) over time
# =============================================================================
fig, axes = plt.subplots(2, 3, figsize=(13, 5.6), sharex=True, sharey=True)
fpt = {  # (dimer_fpt, trimer_fpt) ns, from assembly_per_replica.csv
    ("T2", 1): (1101.6, 2176.8), ("T2", 2): (5616.0, 6822.4), ("T2", 3): (6000.8, 8511.2),
}
for col, r in enumerate([1, 2, 3]):
    for row, v in enumerate(["T2", "T3"]):
        ax = axes[row][col]
        t, mn, cs = load(v, r)
        ax.plot(t, cs, color=PALETTE[3 if v == "T3" else 0], linewidth=0.9, alpha=0.9)
        ax.set_yticks([1, 2, 3]); ax.set_ylim(0.7, 3.3)
        if (v, r) in fpt:
            d, tr = fpt[(v, r)]
            ax.axvline(d, color="#9AC9DB", linestyle=":", linewidth=1.4)
            ax.axvline(tr, color="#F8AC8C", linestyle=":", linewidth=1.4)
        ax.set_title(f"{v} rep0{r}")
        if col == 0: ax.set_ylabel(f"{v}\nlargest cluster size")
        if row == 1: ax.set_xlabel("time (ns)")
axes[0][2].plot([], [], color="#9AC9DB", linestyle=":", label="dimer first-passage")
axes[0][2].plot([], [], color="#F8AC8C", linestyle=":", label="trimer first-passage")
axes[0][2].legend(fontsize=8, loc="center right")
fig.suptitle("Assembly staging by largest cluster size", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(os.path.join(IMG, "fig3_assembly_staging.png")); plt.close(fig)

# =============================================================================
# FIG 4 — interface falsification (T2): recovery / precision / jaccard
# =============================================================================
labels = ["recovery\n(designed found)", "precision\n(CG on-target)", "Jaccard\n(overlap)"]
vals = [0.684, 0.929, 0.65]
fig, ax = plt.subplots(figsize=(7, 4.8))
bars = ax.bar(labels, vals, color=[PALETTE[1], PALETTE[0], PALETTE[2]], width=0.6)
for b, val in zip(bars, vals):
    ax.text(b.get_x() + b.get_width()/2, val + 0.02, f"{val:.2f}", ha="center", fontsize=11)
ax.set_ylim(0, 1.05); ax.set_ylabel("score")
ax.set_title("Self-assembled vs designed interface")
ax.axhline(0.9, color="grey", linestyle="--", linewidth=0.8)
ax.text(2.4, 0.91, "0.90", color="grey", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(IMG, "fig4_interface_falsification.png")); plt.close(fig)

# =============================================================================
# FIG 5 — CG assembly outcome vs atomistic PMF ranking (the cross-check)
# =============================================================================
variants = ["T1", "T2", "T3", "T4"]
pmf_kj   = [210, 265, 302, 175]          # WHAM assembly depth (RANKING only; abs. not converged)
cg_prob  = [None, 0.333, 0.0, None]      # CG p_assemble_trimer (T1/T4 running)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
cg_plot = [0 if p is None else p for p in cg_prob]
colors  = [PALETTE[4] if p is None else PALETTE[0] for p in cg_prob]
b1 = a1.bar(variants, cg_plot, color=colors, width=0.6)
for i, p in enumerate(cg_prob):
    a1.text(i, (0 if p is None else p) + 0.02, "running" if p is None else f"{p:.2f}",
            ha="center", fontsize=10, color="grey" if p is None else "black")
a1.set_ylim(0, 0.5); a1.set_ylabel("CG p_assemble_trimer (3 replicas)")
a1.set_title("CG self-assembly")
b2 = a2.bar(variants, pmf_kj, color=PALETTE[3], width=0.6)
for i, val in enumerate(pmf_kj):
    a2.text(i, val + 4, f"{val}", ha="center", fontsize=10)
a2.set_ylabel("atomistic PMF assembly depth (kJ/mol)")
a2.set_title("Atomistic PMF ranking")
a2.text(0.5, 0.90, "absolute ΔG not converged — use ranking only",
        transform=a2.transAxes, ha="center", fontsize=8, color="grey",
        bbox=dict(boxstyle="round", fc="white", ec="grey", alpha=0.8))
fig.suptitle("CG assembly outcome vs atomistic PMF ranking", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(IMG, "fig5_cg_vs_pmf.png")); plt.close(fig)

print("wrote figures to", IMG)
for fn in sorted(os.listdir(IMG)):
    print("  ", fn)
