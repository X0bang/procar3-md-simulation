#!/usr/bin/env python3
"""T2 CG-MD initial vs assembled state — 2D (top/side) and 3D schematics.

Initial state  = production t=0 (03_equilibration/T2/rep01/eq3.gro): 3 separated helices.
Assembled state= production end  (04_production/T2/rep03/prod.gro): assembled trimer.
The assembled trimer is gathered across PBC (min-image, per chain then relative to chain A)
so it renders intact. Zero deps beyond md_env. Titles short & parenthesis-free (convention).
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
import MDAnalysis as mda

PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]
for _f in ["Arial", "Liberation Sans", "DejaVu Sans"]:
    if any(_f == f.name for f in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = _f; break
plt.rcParams["figure.dpi"] = 130
CHAIN_C = [PALETTE[0], PALETTE[2], PALETTE[3]]
LIPSOL = {"W", "WF", "NA", "CL", "ION", "POPC", "POPE", "POPS"}

CGMD = "/vast/projects/callab_procar_boyue/proCAR3_v1/03-CG-MD"
IMG  = os.path.join(os.path.dirname(os.path.abspath(__file__)), "images")
INIT = (os.path.join(CGMD, "03_equilibration/T2/rep01/eq3.gro"), None)
FIN  = (os.path.join(CGMD, "04_production/T2/rep03/prod.gro"),
        os.path.join(CGMD, "04_production/T2/rep03/prod.tpr"))


def mi(v, b):
    return v - np.round(v / b) * b


def load_state(gro, tpr, gather=False, center_xy=False):
    """Return (list of 3 chains' BB positions in nm, PO4 positions in nm, box)."""
    u = mda.Universe(tpr, gro) if tpr else mda.Universe(gro)
    box = u.dimensions[:3] / 10.0
    prot = u.select_atoms("not resname " + " ".join(LIPSOL))
    per = len(prot) // 3
    chains = [prot[i*per:(i+1)*per] for i in range(3)]
    bb = [c.select_atoms("name BB").positions / 10.0 for c in chains]
    po4 = u.select_atoms("name PO4").positions / 10.0
    if gather:                                   # bring assembled trimer whole across PBC
        cA = bb[0].mean(0)
        bb = [p - (p.mean(0) - cA) + mi(p.mean(0) - cA, box) for p in bb]
    if center_xy:                                # frame the trimer at box centre in xy
        allbb = np.vstack(bb); cen = allbb.mean(0)
        d = np.array([box[0]/2 - cen[0], box[1]/2 - cen[1], 0.0])
        bb = [p + d for p in bb]
        po4 = po4.copy(); po4[:, 0] = (po4[:, 0] + d[0]) % box[0]; po4[:, 1] = (po4[:, 1] + d[1]) % box[1]
    return bb, po4, box


def draw_top(ax, bb, po4, box, triangle=False):
    ax.scatter(po4[:, 0], po4[:, 1], s=3, c="#dcdcdc", alpha=0.45, linewidths=0)
    cens = [p.mean(0) for p in bb]
    for k, p in enumerate(bb):
        ax.plot(p[:, 0], p[:, 1], "-", color=CHAIN_C[k], lw=1.1, alpha=0.7)
        ax.scatter(p[:, 0], p[:, 1], s=16, color=CHAIN_C[k], edgecolors="white",
                   linewidths=0.3, zorder=3, label=f"chain {chr(65+k)}")
    if triangle:
        for i in range(3):
            j = (i + 1) % 3
            ax.plot([cens[i][0], cens[j][0]], [cens[i][1], cens[j][1]], "k--", lw=0.8, alpha=0.6)
            d = np.linalg.norm(cens[i][:2] - cens[j][:2])
            mx, my = (cens[i][0]+cens[j][0])/2, (cens[i][1]+cens[j][1])/2
            ax.text(mx, my, f"{d:.1f} nm", fontsize=8, ha="center", va="center",
                    bbox=dict(boxstyle="round", fc="white", ec="none", alpha=0.8))
    ax.set_xlim(0, box[0]); ax.set_ylim(0, box[1]); ax.set_aspect("equal")
    ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)")


def draw_side(ax, bb, po4, box):
    ax.scatter(po4[:, 0], po4[:, 2], s=3, c="#dcdcdc", alpha=0.45, linewidths=0)
    for k, p in enumerate(bb):
        ax.plot(p[:, 0], p[:, 2], "-", color=CHAIN_C[k], lw=1.3, alpha=0.75)
        ax.scatter(p[:, 0], p[:, 2], s=16, color=CHAIN_C[k], edgecolors="white",
                   linewidths=0.3, zorder=3, label=f"chain {chr(65+k)}")
    ax.set_xlim(0, box[0]); ax.set_ylim(0, box[2])
    ax.set_xlabel("x (nm)"); ax.set_ylabel("z, membrane normal (nm)")


ini = load_state(*INIT)
fin = load_state(*FIN, gather=True, center_xy=True)

# ================= FIG A: 2D initial vs final, 4 panels =================
fig, ax = plt.subplots(2, 2, figsize=(12.5, 10.5))
draw_top (ax[0][0], *ini, triangle=True); ax[0][0].set_title("Initial — top view")
draw_side(ax[0][1], *ini);                ax[0][1].set_title("Initial — side view")
draw_top (ax[1][0], *fin);                ax[1][0].set_title("Assembled — top view")
draw_side(ax[1][1], *fin);                ax[1][1].set_title("Assembled — side view")
ax[0][0].legend(loc="upper left", fontsize=8, framealpha=0.9)
fig.suptitle("T2 self-assembly: three separated helices to an assembled trimer", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(os.path.join(IMG, "fig6_T2_initial_vs_final.png")); plt.close(fig)

# ================= FIG B: 3D initial vs final =================
def draw_3d(ax, bb, po4, box, show_lip=True):
    if show_lip:
        idx = np.arange(0, len(po4), max(1, len(po4)//1200))   # subsample for clarity
        ax.scatter(po4[idx, 0], po4[idx, 1], po4[idx, 2], s=2, c="#dcdcdc", alpha=0.25)
    for k, p in enumerate(bb):
        ax.plot(p[:, 0], p[:, 1], p[:, 2], "-", color=CHAIN_C[k], lw=1.6, alpha=0.8)
        ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=26, color=CHAIN_C[k],
                   edgecolors="white", linewidths=0.3, label=f"chain {chr(65+k)}")
    ax.set_xlim(0, box[0]); ax.set_ylim(0, box[1]); ax.set_zlim(0, box[2])
    ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_zlabel("z (nm)")
    ax.view_init(elev=18, azim=-60)

fig = plt.figure(figsize=(13, 6))
a1 = fig.add_subplot(1, 2, 1, projection="3d")
a2 = fig.add_subplot(1, 2, 2, projection="3d")
draw_3d(a1, *ini); a1.set_title("Initial — three separated helices")
draw_3d(a2, *fin); a2.set_title("Assembled — trimer")
a1.legend(loc="upper left", fontsize=8)
fig.suptitle("T2 CG-MD 3D view: initial vs assembled", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(IMG, "fig7_T2_3d.png")); plt.close(fig)

print("wrote fig6_T2_initial_vs_final.png and fig7_T2_3d.png to", IMG)
