#!/usr/bin/env python3
"""Staged-report figures for CG-MD self-assembly + atomistic dimer arbitration (2026-08-13).

Nature figure spec: single column 89 mm, double column 183 mm; 7 pt sans-serif base,
6 pt ticks, 8 pt bold panel letters; 0.5 pt axes, top/right spines removed, ticks out;
300 dpi. Titles short, no parentheses (project convention). Text English-only in figures.
Reads raw per-frame CSVs from 05_analysis/<V>/data/ and this report's data/. Run with md_env.
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ---- Nature style -----------------------------------------------------------
MM = 1/25.4
COL1, COL15, COL2 = 89*MM, 120*MM, 183*MM         # single / 1.5 / double column widths
PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
VCOL = {"T1": "#9AC9DB", "T2": "#2878B5", "T3": "#C82423", "T4": "#F8AC8C"}
for _f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]:
    if any(_f == f.name for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = _f; break
plt.rcParams.update({
    "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "xtick.direction": "out",
    "ytick.direction": "out", "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.0, "legend.frameon": False, "figure.dpi": 300,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})

CGMD = "/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD"
DATA = os.path.join(CGMD, "05_analysis")
HERE = os.path.dirname(os.path.abspath(__file__))
IMG  = os.path.join(HERE, "images")
RDAT = os.path.join(HERE, "data")
CUT  = 0.65

def panel(ax, letter):
    ax.text(-0.02, 1.06, letter, transform=ax.transAxes, fontsize=8,
            fontweight="bold", ha="right", va="bottom")

def load_cg(v, rep):
    """per-frame: time, min inter-chain dist, per-pair AB/AC/BC, cluster size."""
    t, ab, ac, bc, cs = [], [], [], [], []
    with open(os.path.join(DATA, v, "data", f"mindist_{rep}.csv")) as f:
        for row in csv.DictReader(f):
            t.append(float(row["time_ns"]))
            ab.append(float(row["dist_AB_nm"])); ac.append(float(row["dist_AC_nm"]))
            bc.append(float(row["dist_BC_nm"])); cs.append(int(row["cluster_size"]))
    mn = [min(a, b, c) for a, b, c in zip(ab, ac, bc)]
    return (np.array(t), np.array(mn), np.array(ab), np.array(ac), np.array(bc), np.array(cs))

def roll(y, w):
    y = np.asarray(y, float); n = len(y); half = w // 2; out = np.empty(n)
    for i in range(n):
        lo = max(0, i-half); hi = min(n, i+half+1); out[i] = y[lo:hi].mean()
    return out

# =============================================================================
# FIG 1 — CG inter-chain min distance, all four variants (T1-T4)
# =============================================================================
fig, axes = plt.subplots(4, 3, figsize=(COL2, 0.80*COL2), sharex=True, sharey=True)
for row, v in enumerate(["T1", "T2", "T3", "T4"]):
    for col, rep in enumerate(["rep01", "rep02", "rep03"]):
        ax = axes[row][col]
        t, mn, *_ = load_cg(v, rep)
        ax.plot(t/1000, mn, color=VCOL[v], alpha=0.25, linewidth=0.5)
        ax.plot(t/1000, roll(mn, 63), color=VCOL[v], linewidth=1.2)
        ax.axhline(CUT, color="black", linestyle="--", linewidth=0.5)
        ax.set_ylim(0, 8)
        if row == 0: ax.set_title(rep, fontsize=6)
        if col == 0: ax.set_ylabel(f"{v}\nmin dist (nm)")
        if row == 3: ax.set_xlabel(u"Time (µs)")
        if row == 0 and col == 0: panel(ax, "a")
fig.suptitle("Inter-chain backbone minimum distance", fontsize=7.5, y=1.005)
fig.tight_layout(rect=[0, 0, 1, 0.99])
fig.savefig(os.path.join(IMG, "fig1_interchain_mindist.png")); plt.close(fig)

# =============================================================================
# FIG 2 — encounter statistics, all four variants (meet often vs stick)
# =============================================================================
reps = ["rep01", "rep02", "rep03"]
ENC = {  # per-replica: contact fraction (%), encounter events
    "T1": ([52.9, 84.3, 89.6], [17, 1, 4]),
    "T2": ([91.0, 49.0, 39.9], [24, 48, 18]),
    "T3": ([6.6, 3.1, 4.9],    [191, 130, 168]),
    "T4": ([0.6, 3.2, 2.0],    [26, 74, 66]),
}
order = ["T1", "T2", "T3", "T4"]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(COL2, 0.40*COL2))
# a: mean contact fraction per variant, with per-replica points
xv = np.arange(4)
for i, v in enumerate(order):
    c = ENC[v][0]
    a1.bar(i, np.mean(c), 0.6, color=VCOL[v], alpha=0.85)
    a1.plot([i]*3, c, "o", color="black", ms=2.5, mfc="white", mew=0.6)
a1.set_xticks(xv); a1.set_xticklabels(order)
a1.set_ylabel("Frames in contact <0.65 nm (%)")
a1.set_title("Contact time"); a1.set_ylim(0, 100); panel(a1, "a")
a1.text(0.5, 95, "assemble / dimer", fontsize=5.5, color="grey", ha="center")
a1.text(2.5, 95, "no assembly", fontsize=5.5, color="grey", ha="center")
# b: contact fraction vs encounter events, per replica (the stickiness map)
for v in order:
    c, e = ENC[v]
    a2.scatter(e, c, s=22, color=VCOL[v], edgecolors="white", linewidths=0.4, label=v)
a2.set_xlabel("Encounter events per replica")
a2.set_ylabel("Contact time (%)")
a2.set_title("Meet often versus stick"); a2.legend(loc="center right", ncol=1)
a2.annotate("T3/T4: meet a lot,\nnever stick", xy=(168, 5), xytext=(120, 30),
            fontsize=5.5, color="grey",
            arrowprops=dict(arrowstyle="->", color="grey", lw=0.5))
panel(a2, "b")
fig.suptitle("Encounter frequency versus contact time", fontsize=7.5, y=1.02)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(os.path.join(IMG, "fig2_encounter_stats.png")); plt.close(fig)

# =============================================================================
# FIG 3 — assembly staging (largest cluster size), all four variants
# =============================================================================
fpt = {("T2", "rep01"): (1101.6, 2176.8), ("T2", "rep02"): (5616.0, 6822.4),
       ("T2", "rep03"): (6000.8, 8511.2),
       ("T1", "rep01"): (4760.0, None), ("T1", "rep02"): (1572.0, None),
       ("T1", "rep03"): (1039.2, None)}
fig, axes = plt.subplots(4, 3, figsize=(COL2, 0.80*COL2), sharex=True, sharey=True)
for row, v in enumerate(["T2", "T1", "T3", "T4"]):
    for col, rep in enumerate(reps):
        ax = axes[row][col]
        t, mn, ab, ac, bc, cs = load_cg(v, rep)
        ax.plot(t/1000, cs, color=VCOL[v], linewidth=0.7)
        ax.set_yticks([1, 2, 3]); ax.set_ylim(0.7, 3.3)
        d, tr = fpt.get((v, rep), (None, None))
        if d:  ax.axvline(d/1000, color="#9AC9DB", linestyle=":", linewidth=1.0)
        if tr: ax.axvline(tr/1000, color="#F8AC8C", linestyle=":", linewidth=1.0)
        if row == 0: ax.set_title(rep, fontsize=6)
        if col == 0: ax.set_ylabel(f"{v}\ncluster size")
        if row == 3: ax.set_xlabel(u"Time (µs)")
        if row == 0 and col == 0: panel(ax, "a")
axes[0][2].plot([], [], color="#9AC9DB", linestyle=":", label="dimer FPT")
axes[0][2].plot([], [], color="#F8AC8C", linestyle=":", label="trimer FPT")
axes[0][2].legend(loc="center right")
fig.suptitle("Assembly staging by largest cluster size", fontsize=7.5, y=1.01)
fig.tight_layout(rect=[0, 0, 1, 0.98])
fig.savefig(os.path.join(IMG, "fig3_assembly_staging.png")); plt.close(fig)

# =============================================================================
# FIG 4 — interface falsification (T2)
# =============================================================================
labels = ["recovery", "precision", "Jaccard"]
vals = [0.684, 0.929, 0.65]
fig, ax = plt.subplots(figsize=(COL1, 0.75*COL1))
bars = ax.bar(labels, vals, color=[PALETTE[1], PALETTE[0], PALETTE[2]], width=0.62)
for b, val in zip(bars, vals):
    ax.text(b.get_x()+b.get_width()/2, val+0.02, f"{val:.2f}", ha="center", fontsize=6)
ax.set_ylim(0, 1.05); ax.set_ylabel("Score")
ax.set_title("Self-assembled versus designed interface")
ax.axhline(0.9, color="grey", linestyle="--", linewidth=0.5)
fig.tight_layout()
fig.savefig(os.path.join(IMG, "fig4_interface_falsification.png")); plt.close(fig)

# =============================================================================
# FIG 5 — v2/v3 diagnostic: aligned self-assembly + dimer-seed (kinetic vs thermo)
# =============================================================================
fig, (a1, a2) = plt.subplots(1, 2, figsize=(COL2, 0.40*COL2))
# a: T3_v2 aligned-orientation self-assembly — min inter-chain distance (3 reps)
for rep in reps:
    t, mn, *_ = load_cg("T3_v2", rep)
    a1.plot(t/1000, roll(mn, 63), color=VCOL["T3"], linewidth=1.0, alpha=0.85)
a1.axhline(CUT, color="black", linestyle="--", linewidth=0.5)
a1.set_ylim(0, 8); a1.set_xlabel(u"Time (µs)"); a1.set_ylabel("Min inter-chain dist (nm)")
a1.set_title("T3 aligned self-assembly"); panel(a1, "a")
a1.text(0.96, 0.90, "3/3 no assembly", transform=a1.transAxes, ha="right", fontsize=6)
# b: dimer-seed A-B contact fraction over time — T1_v2 (holds) vs T3_v3 (dissociates)
def ab_contact_curve(v, win=125):
    curves = []
    for rep in reps:
        t, mn, ab, ac, bc, cs = load_cg(v, rep)
        curves.append((t/1000, roll((ab <= CUT).astype(float)*100, win)))
    return curves
for rep_curves, col, lab in [(ab_contact_curve("T1_v2"), VCOL["T1"], "T1 seeded dimer"),
                             (ab_contact_curve("T3_v3"), VCOL["T3"], "T3 seeded dimer")]:
    for k, (tt, cc) in enumerate(rep_curves):
        a2.plot(tt, cc, color=col, linewidth=1.0, alpha=0.8, label=lab if k == 0 else None)
a2.set_ylim(-3, 103); a2.set_xlabel(u"Time (µs)"); a2.set_ylabel("A-B seed contact (%)")
a2.set_title("Seeded dimer survival"); a2.legend(loc="center right"); panel(a2, "b")
fig.suptitle("Aligned self-assembly and seeded-dimer diagnostics", fontsize=7.5, y=1.02)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(os.path.join(IMG, "fig5_v2v3_diagnostic.png")); plt.close(fig)

# =============================================================================
# FIG 6 — atomistic dimer arbitration: A-B distance over 50 ns, T3 vs T1
# =============================================================================
def load_atom(v):
    t, m, c = [], [], []
    with open(os.path.join(RDAT, f"atomistic_dimer_{v}.csv")) as f:
        for row in csv.DictReader(f):
            t.append(float(row["time_ns"])); m.append(float(row["min_atom_nm"]))
            c.append(float(row["centroid_nm"]))
    return np.array(t), np.array(m), np.array(c)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(COL2, 0.38*COL2), sharex=True)
for v in ["T3", "T1"]:
    t, m, c = load_atom(v)
    a1.plot(t, m, color=VCOL[v], alpha=0.30, linewidth=0.5)
    a1.plot(t, roll(m, 50), color=VCOL[v], linewidth=1.2, label=f"{v} dimer")
    a2.plot(t, c, color=VCOL[v], alpha=0.30, linewidth=0.5)
    a2.plot(t, roll(c, 50), color=VCOL[v], linewidth=1.2, label=f"{v} dimer")
a1.axhline(0.35, color="grey", linestyle="--", linewidth=0.5)
a1.set_ylabel("A-B min atom dist (nm)"); a1.set_xlabel("Time (ns)")
a1.set_title("Minimum atom distance"); a1.legend(loc="upper left"); a1.set_ylim(0, 0.9); panel(a1, "a")
a2.set_ylabel("A-B centroid dist (nm)"); a2.set_xlabel("Time (ns)")
a2.set_title("Centroid distance"); a2.legend(loc="upper right"); panel(a2, "b")
fig.suptitle("Atomistic A-B dimer stability over 50 ns", fontsize=7.5, y=1.02)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(os.path.join(IMG, "fig6_atomistic_dimer.png")); plt.close(fig)

# =============================================================================
# FIG 7 — synthesis: CG vs atomistic verdict on the T3 dimer
# =============================================================================
fig, ax = plt.subplots(figsize=(COL15, 0.52*COL15))
cats = ["CG random\nself-assembly", "CG aligned\nself-assembly", "CG seeded\ndimer",
        "Atomistic\ndimer 50 ns"]
# T3 A-B / dimer survival as a single comparable "contact %" proxy
t3_vals = [0, 0, 0, 100]          # % dimer-contact retained (T3)
t1_vals = [None, None, 100, 100]  # T1 where available
xp = np.arange(len(cats)); w = 0.38
ax.bar(xp-w/2, t3_vals, w, color=VCOL["T3"], label="T3")
t1_plot = [0 if v is None else v for v in t1_vals]
ax.bar(xp+w/2, t1_plot, w, color=VCOL["T1"], label="T1")
for i, v in enumerate(t1_vals):
    if v is None: ax.text(i+w/2, 3, "n/a", ha="center", fontsize=5.5, color="grey")
ax.axvline(2.5, color="grey", linestyle=":", linewidth=0.6)
ax.text(1.0, 105, "MARTINI CG", ha="center", fontsize=6, color="grey")
ax.text(3.0, 105, "CHARMM36m", ha="center", fontsize=6, color="grey")
ax.set_ylim(0, 118); ax.set_ylabel("Dimer contact retained (%)")
ax.set_xticks(xp); ax.set_xticklabels(cats, fontsize=5.5)
ax.set_title("Same T3 dimer: CG dissociates, atomistic holds")
ax.legend(loc="center left")
fig.tight_layout()
fig.savefig(os.path.join(IMG, "fig7_cg_vs_atomistic.png")); plt.close(fig)

# =============================================================================
# FIG 8 — atomistic A-B dimer PMF (umbrella sampling, WHAM), T3 vs T1
# =============================================================================
def load_pmf(v):
    a = np.array([[float(x) for x in l.split()]
                  for l in open(os.path.join(RDAT, f"pmf_{v}_dimer.xvg"))
                  if l[0] not in "#@" and len(l.split()) >= 2])
    d, g = a[:, 0], a[:, 1]
    return d, g - g.min()
def load_bs(v):
    """bootstrap stderr column if available (bsResult.xvg col 3), else None."""
    p = os.path.join(RDAT, f"bsResult_{v}_dimer.xvg")
    if not os.path.exists(p): return None
    rows = [l.split() for l in open(p) if l[0] not in "#@" and len(l.split()) >= 3]
    if not rows: return None
    a = np.array([[float(x) for x in r] for r in rows])
    return a[:, 0], a[:, 2]
fig, ax = plt.subplots(figsize=(COL1, 0.80*COL1))
for v in ["T3", "T1"]:
    d, g = load_pmf(v)
    ax.plot(d, g, color=VCOL[v], linewidth=1.4,
            label=f"{v} dimer  (well {g[d>=d.max()-0.5].mean()/4.184:.1f} kcal/mol)")
    bs = load_bs(v)
    if bs is not None:
        db, err = bs
        gi = np.interp(db, d, g)
        ax.fill_between(db, gi-err, gi+err, color=VCOL[v], alpha=0.18, linewidth=0)
ax.axhline(0, color="grey", linewidth=0.4)
ax.set_xlabel("A-B centroid distance (nm)")
ax.set_ylabel("PMF (kJ/mol)")
ax.set_title("Atomistic A-B dimer PMF")
ax.legend(loc="lower right")
ax.text(0.03, 0.96, "T3 tail not fully converged\n(depth is a lower bound)",
        transform=ax.transAxes, fontsize=5, color="grey", va="top")
fig.tight_layout()
fig.savefig(os.path.join(IMG, "fig8_dimer_pmf.png")); plt.close(fig)

print("wrote figures to", IMG)
for fn in sorted(os.listdir(IMG)):
    print("  ", fn)
