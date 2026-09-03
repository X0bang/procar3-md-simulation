#!/usr/bin/env python3
"""生成 fig00 – fig11。fig12(三维视图)另走 render_3d.pml + annotate_3d.py。

依赖 compute_diagnostics.py 产出的 data/*.npy / *.npz,以及 v1 的 WHAM 结果。

运行:
    cd <04-umbrella_sampling-single-helix>
    ~/.conda/envs/md_env/bin/python3 <REPORT>/scripts/make_figures.py

⚠️ 标题约定:简短、**不含括号**、纯英文。限定词放轴标签或正文。
"""
import os, sys
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_common import plt, PALETTE, rd

REPORT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG, DATA = f"{REPORT}/images", f"{REPORT}/data"
CMP = "07_hysteresis/T2/compare"
os.makedirs(IMG, exist_ok=True)

RT = 0.001987 * 310
DG   = {'T1': -3.277, 'T2': -2.103, 'T3': -5.006, 'T4': -5.867}   # dgpred
EXPR = {'T1': 8.1,    'T2': 3.1,    'T3': 13.9,   'T4': 6.0}      # strepMAB Geomean 相对 2543
FZ   = {'T1': 483,    'T2': 435,    'T3': 445,    'T4': 435}      # +z SMD 峰值力
RZ   = {'T1': [371, 387], 'T2': [380, 442], 'T3': [367, 341], 'T4': [439, 402]}
OCC  = {'T1': 0.864, 'T2': 0.853, 'T3': 0.862, 'T4': 0.665}       # 界面接触占有率
ISO  = {'T1': 1.96,  'T2': 3.71,  'T3': 2.85,  'T4': 2.41}        # 未组装时暴露极性面积 nm^2
NPOL = {'T1': 0,     'T2': 3,     'T3': 3,     'T4': 2}           # 膜内极性残基数
O = ['T1', 'T2', 'T3', 'T4']


def fig00_setup():
    from matplotlib.patches import FancyArrowPatch, Rectangle
    d = np.load(f"{DATA}/setup_T2.npz")
    box, Pu, Pl, Ps = d["box"], d["Pu"], d["Pl"], d["Ps"]
    ca, core, krg = d["ca"], d["core"], d["krg"]
    zu, zl = Pu[:, 2].mean(), Pl[:, 2].mean(); mid = (zu + zl) / 2
    KRG = "#7030a0"
    fig, ax = plt.subplots(figsize=(7.8, 7.4))
    ax.add_patch(Rectangle((0, zu + .25), box[0], box[2] - zu - .25, color="#dceef7", zorder=0))
    ax.add_patch(Rectangle((0, 0), box[0], zl - .25, color="#dceef7", zorder=0))
    ax.add_patch(Rectangle((0, zl), box[0], zu - zl, color="#f5efdc", zorder=0))
    ax.text(.2, mid + 1.3, "lipid acyl core", fontsize=10, color="#8a7a46", va="center")
    ax.text(.2, box[2] - .4, "water, extracellular side", fontsize=9.5, color="#4a7f9c", va="top")
    ax.text(.2, .3, "water, cytoplasmic side", fontsize=9.5, color="#4a7f9c", va="bottom")
    ax.scatter(Pu[:, 0], Pu[:, 2], s=24, color=PALETTE[0], alpha=.8, zorder=2)
    ax.scatter(Pl[:, 0], Pl[:, 2], s=24, color=PALETTE[2], alpha=.8, zorder=2)
    ax.scatter(Ps[:, 0], Ps[:, 2], s=28, marker="D", color=PALETTE[3], alpha=.85, zorder=3)
    ax.axhline(zu, color=PALETTE[0], lw=1.1, ls="--", alpha=.55, zorder=2)
    ax.axhline(zl, color=PALETTE[2], lw=1.1, ls="--", alpha=.55, zorder=2)
    ax.plot(ca[:, 0], ca[:, 2], "-", color="#3b3b3b", lw=1.5, alpha=.45, zorder=4)
    ax.scatter(ca[:, 0], ca[:, 2], s=48, color="#9a9a9a", edgecolor="k", lw=.5, zorder=5)
    ax.scatter(core[:, 0], core[:, 2], s=76, color=PALETTE[4], edgecolor="k", lw=.7, zorder=6)
    ax.scatter(krg[:, 0], krg[:, 2], s=34, color=KRG, edgecolor="k", lw=.3, marker="s", zorder=7)
    cx, cz = core[:, 0].mean(), core[:, 2].mean()
    ax.add_patch(FancyArrowPatch((cx, zu + .15), (cx, box[2] - .45), arrowstyle="-|>",
                                 mutation_scale=28, lw=3.8, color=PALETTE[3], zorder=9))
    ax.text(cx + .22, (zu + box[2]) / 2 + .15, "pull direction", color=PALETTE[3],
            fontsize=13, fontweight="bold", rotation=90, va="center", ha="left", zorder=10)
    ax.add_patch(FancyArrowPatch((cx - .55, zl - .15), (cx - .55, .5), arrowstyle="-|>",
                                 mutation_scale=20, lw=2.2, color="#6a6a6a",
                                 ls=(0, (4, 2.5)), zorder=9))
    ax.text(cx - .78, (zl + .5) / 2, "probe direction", color="#5a5a5a", fontsize=10,
            rotation=90, va="center", ha="right", zorder=10)
    ax.annotate("", xy=(box[0] - .3, zu), xytext=(box[0] - .3, zl),
                arrowprops=dict(arrowstyle="<->", color="k", lw=1.3))
    ax.text(box[0] - .45, mid - .9, "P to P\n4.07 nm", fontsize=10, ha="right", va="center")
    ax.annotate("pull group\nhelix core, residues 7 to 24", xy=(core[:, 0].min() - .05, cz),
                xytext=(1.35, cz + .35), fontsize=10, color="#a02020", ha="center", va="center",
                arrowprops=dict(arrowstyle="->", color="#a02020", lw=1.3))
    ax.annotate("KRG, positive inside", xy=(krg[:, 0].min(), krg[:, 2].mean()),
                xytext=(1.5, zl - 1.0), fontsize=10, color=KRG, ha="center",
                arrowprops=dict(arrowstyle="->", color=KRG, lw=1.3))
    ax.annotate("reference group\nlower leaflet phosphates", xy=(7.6, zl),
                xytext=(7.4, zl - 1.5), fontsize=9.5, color="#a8641f", ha="center",
                arrowprops=dict(arrowstyle="->", color="#a8641f", lw=1.2))
    ax.set_xlim(0, box[0]); ax.set_ylim(0, box[2])
    ax.set_xlabel("x / nm"); ax.set_ylabel("z / nm")
    ax.set_title("Initial transmembrane state and pulling geometry")
    h = [plt.Line2D([], [], marker='o', ls='', color=PALETTE[0], ms=7, label="POPC phosphate, upper"),
         plt.Line2D([], [], marker='o', ls='', color=PALETTE[2], ms=7, label="POPE phosphate, lower"),
         plt.Line2D([], [], marker='D', ls='', color=PALETTE[3], ms=6, label="POPS phosphate, lower"),
         plt.Line2D([], [], marker='o', ls='', color=PALETTE[4], mec='k', ms=8, label="helix core CA, pull group"),
         plt.Line2D([], [], marker='o', ls='', color="#9a9a9a", mec='k', ms=7, label="flanking CA"),
         plt.Line2D([], [], marker='s', ls='', color=KRG, ms=6, label="KRG atoms")]
    ax.legend(handles=h, fontsize=8.4, loc="upper right", framealpha=.95)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig00_system_setup.png"); plt.close()


def fig01_pmf():
    x, y = rd(f"{CMP}/pmf5_fwd.xvg"); y -= y.min()
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(x - 2.015, y, color=PALETTE[0], lw=2.5)
    ax[0].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[0].set_ylabel("PMF / kcal mol$^{-1}$")
    ax[0].set_title("PMF along the pulling coordinate"); ax[0].grid(alpha=.25)
    sl = np.gradient(y, x)
    ax[1].plot(x - 2.015, sl, color=PALETTE[3], lw=2.5)
    ax[1].axhline(0, color="k", lw=1.2, ls=":")
    ax[1].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[1].set_ylabel("Slope / kcal mol$^{-1}$ nm$^{-1}$")
    ax[1].set_title("Slope never approaches zero"); ax[1].grid(alpha=.25)
    ax[1].text(.04, .9, r"a plateau requires slope $\to$ 0", transform=ax[1].transAxes, fontsize=10)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig01_pmf_no_plateau.png"); plt.close()


def _rows():
    return np.load(f"{DATA}/perwin_T2.npy", allow_pickle=True)


def fig02_degeneracy():
    r = _rows()
    xi = np.array([q["xi"] for q in r]); dep = np.array([q["depth"] for q in r])
    nom, real = xi - xi[0], dep - dep[0]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(nom, nom, color="k", ls="--", lw=1.5, label="ideal, no membrane response")
    ax[0].plot(nom, real, "o-", color=PALETTE[3], lw=2.5, ms=6, label="measured, local reference")
    ax[0].fill_between(nom, real, nom, color=PALETTE[2], alpha=.45, label="absorbed by membrane")
    ax[0].set_xlabel("Nominal coordinate displacement / nm")
    ax[0].set_ylabel("Real displacement vs local membrane / nm")
    ax[0].set_title("Coordinate degeneracy")
    ax[0].legend(fontsize=9, loc="upper left"); ax[0].grid(alpha=.25)
    eff = np.where(nom > .15, real / np.maximum(nom, 1e-9), np.nan) * 100
    ax[1].plot(nom, eff, "o-", color=PALETTE[0], lw=2.5, ms=6)
    ax[1].axhline(100, color="k", ls="--", lw=1.2, label="no degeneracy")
    ax[1].set_ylim(0, 120); ax[1].legend(fontsize=9)
    ax[1].set_xlabel("Nominal coordinate displacement / nm")
    ax[1].set_ylabel("Coordinate efficiency / %")
    ax[1].set_title("A third of the coordinate is not real"); ax[1].grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig02_coordinate_degeneracy.png"); plt.close()


def fig03_membrane():
    r = _rows()
    xi = np.array([q["xi"] for q in r]) - 2.015
    up = np.array([q["up"] for q in r]); lo = np.array([q["lo"] for q in r])
    thL = np.array([q["thL"] for q in r]); thF = np.array([q["thF"] for q in r])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(xi, up, "o-", color=PALETTE[0], lw=2.5, ms=6, label="upper leaflet")
    ax[0].plot(xi, lo, "s-", color=PALETTE[3], lw=2.5, ms=6, label="lower leaflet")
    ax[0].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[0].set_ylabel("Local rise vs far field / nm")
    ax[0].set_title("Both leaflets rise by the same amount")
    ax[0].legend(fontsize=10); ax[0].grid(alpha=.25)
    ax[1].plot(xi, thL, "o-", color=PALETTE[0], lw=2.5, ms=6, label="local, within 1.5 nm of helix")
    ax[1].plot(xi, thF, "s--", color="grey", lw=2, ms=5, label="far field, beyond 3.2 nm")
    ax[1].set_ylim(3.4, 4.6)
    ax[1].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[1].set_ylabel("Phosphate-to-phosphate thickness / nm")
    ax[1].set_title("Local thickness is unchanged")
    ax[1].legend(fontsize=9); ax[1].grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig03_membrane_follows_helix.png"); plt.close()


def fig04_decay():
    prof = np.load(f"{DATA}/decay.npy", allow_pickle=True).item()
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for w, c, l in [(0, PALETTE[1], "start of pull"), (25, PALETTE[3], "end of pull")]:
        p = np.array(prof[w])
        ax.plot(p[:, 0], p[:, 1], "o-", color=c, lw=2.5, ms=6, label=l)
    ax.axvline(4.93, color="k", ls=":", lw=1.5)
    ax.text(4.83, .95, "box half-width", rotation=90, va="top", ha="right", fontsize=9)
    ax.set_xlabel("Lateral distance from helix / nm")
    ax.set_ylabel("Upper leaflet rise / nm")
    ax.set_title("Deformation decays over about 1.5 nm")
    ax.legend(fontsize=10); ax.grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig04_deformation_decay.png"); plt.close()


def fig05_helix():
    r = _rows()
    xi = np.array([q["xi"] for q in r]) - 2.015
    tilt = np.array([q["tilt"] for q in r]); tsd = np.array([q["tiltsd"] for q in r])
    ac = np.array([q["ac"] for q in r])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].errorbar(xi, tilt, yerr=tsd, fmt="o-", color=PALETTE[0], lw=2.5, ms=6, capsize=3)
    ax[0].axhline(90, color=PALETTE[3], ls="--", lw=2)
    ax[0].text(xi[0], 85, "orientation required for the interfacial state",
               color=PALETTE[3], fontsize=9, va="top")
    ax[0].axhline(41.5, color="grey", ls=":", lw=1.5)
    ax[0].text(xi[-1], 44, "maximum over all 1890 frames", color="grey", fontsize=9, ha="right")
    ax[0].set_ylim(0, 100)
    ax[0].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[0].set_ylabel("Tilt from bilayer normal / degrees")
    ax[0].set_title("The helix never rotates"); ax[0].grid(alpha=.25)
    ax[1].plot(xi, ac / ac[0] * 100, "o-", color=PALETTE[0], lw=2.5, ms=6)
    ax[1].axhline(100, color="grey", ls=":", lw=1.2); ax[1].set_ylim(0, 110)
    ax[1].set_xlabel("Helix core position relative to bilayer centre / nm")
    ax[1].set_ylabel("Acyl chain contacts, percent of start")
    ax[1].set_title("The helix stays buried in lipid"); ax[1].grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig05_helix_never_leaves.png"); plt.close()


def fig06_water():
    r = _rows()
    xi = np.array([q["xi"] for q in r]) - 2.015
    wg = np.array([q["wg"] for q in r]); wl = np.array([q["wl"] for q in r])
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.plot(xi, wg, "o-", color=PALETTE[3], lw=2.5, ms=6, label="global midplane, retracted")
    ax.plot(xi, wl, "s-", color=PALETTE[0], lw=2.5, ms=6, label="local midplane, correct")
    ax.set_xlabel("Helix core position relative to bilayer centre / nm")
    ax.set_ylabel("Water molecules in hydrophobic core")
    ax.set_title("The water pore was a reference frame artefact")
    ax.legend(fontsize=10); ax.grid(alpha=.25)
    ax.annotate("", xy=(xi[-1], wl[-1]), xytext=(xi[-1], wg[-1]),
                arrowprops=dict(arrowstyle="<->", color="k", lw=1.2))
    ax.text(xi[-1] - .08, (wg[-1] + wl[-1]) / 2, "16-fold\novercount",
            ha="right", va="center", fontsize=9)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig06_water_artefact.png"); plt.close()


def fig07_budget():
    """⚠️ 弯曲项用 CHARMM36 POPC 自己的 κ = 31.6 kT(Venable 2015),
    不是实验值 19.2 kT(Nagle 2017)。用错会把这一项低估成 10-21。"""
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    items = ["Membrane\nbending", "Partial\nunfolding", "Area\ncompression"]
    vals = [31.0, 3.5, 0.7]
    b = ax.bar(items, vals, color=[PALETTE[0], PALETTE[1], PALETTE[2]], edgecolor="k", lw=.6)
    ax.errorbar(items, vals, yerr=[[0, 2.5, 0], [0, 2.5, 0]], fmt="none",
                ecolor="k", capsize=4, lw=1.2)
    tot = sum(vals)
    ax.axhline(43.7, color=PALETTE[3], ls="--", lw=2.2)
    ax.text(2.45, 44.6, "measured PMF, 41 to 46", color=PALETTE[3], fontsize=10, ha="right")
    ax.axhline(tot, color="grey", ls=":", lw=1.8)
    ax.text(2.45, tot - 2.4, f"deformation total, {tot:.0f}", color="grey", fontsize=10, ha="right")
    ax.set_ylabel("Free energy / kcal mol$^{-1}$")
    ax.set_title("Deformation work accounts for most of the PMF")
    ax.set_ylim(0, 52); ax.grid(alpha=.25, axis="y")
    for r_, v in zip(b, vals):
        ax.text(r_.get_x() + r_.get_width() / 2, v + 1, f"{v:.1f}", ha="center", fontsize=10)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig07_energy_budget.png"); plt.close()


def fig08_smd():
    xp = np.arange(4); w = .36
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].bar(xp - w / 2, [FZ[t] for t in O], w, color=PALETTE[0], edgecolor="k", lw=.6,
              label="pull through upper leaflet")
    rm = [np.mean(RZ[t]) for t in O]; rs = [abs(RZ[t][1] - RZ[t][0]) / 2 for t in O]
    ax[0].bar(xp + w / 2, rm, w, yerr=rs, color=PALETTE[2], edgecolor="k", lw=.6, capsize=4,
              label="pull through lower leaflet")
    ax[0].set_xticks(xp); ax[0].set_xticklabels(O)
    ax[0].set_ylabel("Peak pulling force / kJ mol$^{-1}$ nm$^{-1}$")
    ax[0].set_title("Peak force does not separate the constructs")
    ax[0].legend(fontsize=9); ax[0].grid(alpha=.25, axis="y"); ax[0].set_ylim(0, 560)
    sp = spearmanr([FZ[t] for t in O], [DG[t] for t in O])
    ax[1].scatter([DG[t] for t in O], [FZ[t] for t in O], s=130, color=PALETTE[0],
                  edgecolor="k", zorder=3)
    for t in O:
        ax[1].annotate(t, (DG[t], FZ[t]), xytext=(6, 6), textcoords="offset points", fontsize=10)
    ax[1].set_xlabel("dgpred insertion free energy / kcal mol$^{-1}$")
    ax[1].set_ylabel("Peak pulling force / kJ mol$^{-1}$ nm$^{-1}$")
    ax[1].set_title("No correlation with the sequence prediction")
    ax[1].text(.04, .06, f"Spearman = {sp.statistic:+.2f},  p = {sp.pvalue:.2f}",
               transform=ax[1].transAxes, fontsize=10)
    ax[1].grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig08_smd_no_discrimination.png"); plt.close()


def fig09_hysteresis():
    """⚠️ 这张图记录一个**已作废**的检验:反向支从正向 SMD 终点播种,
    读数端两支共享构象,所以"收敛"是假象。"""
    blk = [("5 to 9.5", 56.67, 45.29), ("7 to 11.5", 53.90, 46.58),
           ("10 to 16", 47.27, 45.38), ("15 to 25", 45.16, 44.81)]
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    ax.plot(range(4), [b[1] for b in blk], "o-", color=PALETTE[0], lw=2.5, ms=7, label="forward branch")
    ax.plot(range(4), [b[2] for b in blk], "s-", color=PALETTE[3], lw=2.5, ms=7, label="reverse branch")
    ax.set_xticks(range(4)); ax.set_xticklabels([b[0] for b in blk])
    ax.set_xlabel("Analysis time window / ns")
    ax.set_ylabel("PMF endpoint / kcal mol$^{-1}$")
    ax.set_title("Apparent convergence is an artefact of seeding")
    ax.legend(fontsize=10); ax.grid(alpha=.25)
    ax.annotate("still falling", xy=(2.5, 46.5), xytext=(1.1, 52), fontsize=10, color=PALETTE[0],
                arrowprops=dict(arrowstyle="->", color=PALETTE[0], lw=1.4))
    ax.annotate("pinned by the forward endpoint", xy=(2.5, 45.3), xytext=(.15, 42.5),
                fontsize=10, color=PALETTE[3],
                arrowprops=dict(arrowstyle="->", color=PALETTE[3], lw=1.4))
    plt.tight_layout(); plt.savefig(f"{IMG}/fig09_hysteresis_invalid.png"); plt.close()


def fig10_saturation():
    """报告最重要的一张。论证用满 4 个点,不依赖小样本相关性。

    三聚体浓度 ∝ 单体浓度^3(Elazar 2016:同源二聚体中单体效应被算两次)。
    ×4 校正来自同一篇:Lep/Hessa 标度被系统压缩 3-4 倍。
    """
    from itertools import cycle
    cmap = dict(zip(O, [PALETTE[1], PALETTE[3], PALETTE[2], PALETTE[4]]))
    fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.3))
    g = np.linspace(-26, 4, 500)
    ax[0].plot(g, 1 / (1 + np.exp(g / RT)), color=PALETTE[0], lw=2.5, zorder=2)
    ax[0].axvspan(-26, -6, color=PALETTE[1], alpha=.16, zorder=0)
    ax[0].text(-16, .42, "saturated region", ha="center", fontsize=11, color="#1c5a86")
    off = {'T2': (8, -18), 'T1': (-4, -22), 'T3': (-16, -20), 'T4': (-26, -14)}
    for t in O:
        P = 1 / (1 + np.exp(DG[t] / RT))
        ax[0].scatter([DG[t]], [P], s=150, color=cmap[t], edgecolor="k", zorder=5)
        ax[0].annotate(t, (DG[t], P), xytext=off[t], textcoords="offset points",
                       fontsize=10, fontweight="bold")
        ax[0].scatter([DG[t] * 4], [1 / (1 + np.exp(DG[t] * 4 / RT))], s=120, marker="^",
                      color=cmap[t], edgecolor="k", zorder=5)
    ax[0].axhline(1, color="grey", ls=":", lw=1.2, zorder=1)
    ax[0].set_xlabel("Insertion free energy / kcal mol$^{-1}$")
    ax[0].set_ylabel("Fraction inserted")
    ax[0].set_title("All four constructs sit in the saturated region")
    ax[0].set_ylim(-.04, 1.10); ax[0].set_xlim(-26, 4); ax[0].grid(alpha=.22, zorder=0)
    ax[0].scatter([], [], s=110, color="grey", edgecolor="k", label="dgpred as published")
    ax[0].scatter([], [], s=100, marker="^", color="grey", edgecolor="k", label="dgpred scaled by four")
    ax[0].legend(fontsize=9, loc="center left")
    P2, P3 = (1 / (1 + np.exp(DG[t] / RT)) for t in ['T2', 'T3'])
    P2b, P3b = (1 / (1 + np.exp(DG[t] * 4 / RT)) for t in ['T2', 'T3'])
    bars = [("Insertion\nas published", (P3 / P2) ** 3),
            ("Insertion\nscaled by four", (P3b / P2b) ** 3),
            ("Measured\nexpression", EXPR['T3'] / EXPR['T2'])]
    b = ax[1].bar([x[0] for x in bars], [x[1] for x in bars],
                  color=[PALETTE[1], PALETTE[2], PALETTE[3]], edgecolor="k", lw=.6)
    ax[1].axhline(1, color="grey", ls=":", lw=1.2)
    ax[1].set_ylabel("T3 to T2 ratio"); ax[1].set_ylim(0, 5.8); ax[1].grid(alpha=.22, axis="y")
    ax[1].set_title("Insertion cannot produce the observed difference")
    for r_, x in zip(b, bars):
        ax[1].text(r_.get_x() + r_.get_width() / 2, x[1] + .13, f"{x[1]:.2f}x",
                   ha="center", fontsize=11, fontweight="bold")
    ax[1].text(.5, .80, "trimer level scales as the cube\nof monomer concentration",
               transform=ax[1].transAxes, fontsize=9.5, ha="center", style="italic")
    plt.tight_layout(); plt.savefig(f"{IMG}/fig10_insertion_saturated.png"); plt.close()


def fig11_erqc():
    """⚠️ n=4,Spearman = -0.60 但 p = 0.40 不显著。图上必须标出来。"""
    sig = {t: ISO[t] * (1 - OCC[t]) for t in O}
    cmap = dict(zip(O, [PALETTE[1], PALETTE[3], PALETTE[2], PALETTE[4]]))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
    xp = np.arange(4); w = .36
    ax[0].bar(xp - w / 2, [ISO[t] for t in O], w, color=PALETTE[0], edgecolor="k", lw=.6,
              label="exposed polar area when unassembled")
    ax2 = ax[0].twinx()
    ax2.bar(xp + w / 2, [(1 - OCC[t]) * 100 for t in O], w, color=PALETTE[2],
            edgecolor="k", lw=.6, label="time unassembled")
    ax[0].set_xticks(xp); ax[0].set_xticklabels([f"{t}\n{NPOL[t]} polar" for t in O])
    ax[0].set_ylabel("Exposed intramembrane polar area / nm$^2$", color="#1c5a86")
    ax2.set_ylabel("Fraction of time unassembled / %", color="#a8641f")
    ax[0].set_title("Two independent contributions to the retention signal")
    h1, l1 = ax[0].get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax[0].legend(h1 + h2, l1 + l2, fontsize=8.5, loc="upper left"); ax[0].grid(alpha=.25, axis="y")
    sp = spearmanr([sig[t] for t in O], [EXPR[t] for t in O])
    for t in O:
        ax[1].scatter([sig[t]], [EXPR[t]], s=150, color=cmap[t], edgecolor="k", zorder=3)
        ax[1].annotate(t, (sig[t], EXPR[t]), xytext=(7, 5), textcoords="offset points", fontsize=11)
    ax[1].set_xlabel("Retention signal, exposed area times time unassembled")
    ax[1].set_ylabel("Surface expression / %")
    ax[1].set_title("Retention signal tracks expression but n is four")
    ax[1].text(.03, .06, f"Spearman = {sp.statistic:+.2f},  p = {sp.pvalue:.2f}  not significant",
               transform=ax[1].transAxes, fontsize=9.5)
    ax[1].grid(alpha=.25)
    plt.tight_layout(); plt.savefig(f"{IMG}/fig11_erqc_signal.png"); plt.close()


if __name__ == "__main__":
    if not os.path.isdir("07_hysteresis"):
        sys.exit("请在 04-umbrella_sampling-single-helix/ 目录下运行")
    for fn in [fig00_setup, fig01_pmf, fig02_degeneracy, fig03_membrane, fig04_decay,
               fig05_helix, fig06_water, fig07_budget, fig08_smd, fig09_hysteresis,
               fig10_saturation, fig11_erqc]:
        fn(); print(f"  {fn.__name__} ok")
    print(f"\n-> {IMG}")
