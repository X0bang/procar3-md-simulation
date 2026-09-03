#!/usr/bin/env python3
"""fig12_3d_side.png 的第二步:在 PyMOL 渲染图上叠加拉伸箭头与标注。

完整流程(两步):
    1) module load pymol
       sed 's|RENDER_OUT|<REPORT>/images/fig12_3d_side.png|' scripts/render_3d.pml > /tmp/r.pml
       pymol -cq /tmp/r.pml
    2) ~/.conda/envs/md_env/bin/python3 scripts/annotate_3d.py

第 2 步**就地覆盖**第 1 步的输出。若要重跑,必须先重跑第 1 步拿到干净的渲染图,
否则会在已标注的图上再叠一层。

⚠️ 箭头与标注的位置是**图像相对坐标**(0-1),按 render_3d.pml 的固定视角目测标定。
   改动 render_3d.pml 的 zoom / turn 之后,这些坐标必须重新调。
"""
import sys, os
import numpy as np
import matplotlib.image as mpimg
from matplotlib.patches import FancyArrowPatch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_common import plt, PALETTE

REPORT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG = f"{REPORT}/images/fig12_3d_side.png"

img = mpimg.imread(IMG)

# 裁掉 PyMOL 留下的大片白边
g = img[..., :3].mean(-1) if img.ndim == 3 else img
rows = np.where(g.min(1) < 0.97)[0]
cols = np.where(g.min(0) < 0.97)[0]
img = img[max(0, rows[0] - 30):rows[-1] + 30, max(0, cols[0] - 20):cols[-1] + 20]
H, W = img.shape[:2]

fig, ax = plt.subplots(figsize=(9.6, 9.6 * H / W))
ax.imshow(img)
ax.axis("off")
fx = lambda u: u * W
fy = lambda v: v * H

# 螺旋在图像中的相对位置(见文件头警告)
hx, ytop, ybot = 0.545, 0.30, 0.72

# 主拉伸方向 +z
ax.add_patch(FancyArrowPatch((fx(hx), fy(ytop - 0.015)), (fx(hx), fy(0.045)),
                             arrowstyle="-|>", mutation_scale=32, lw=4.5,
                             color=PALETTE[3], zorder=6))
ax.text(fx(hx + 0.022), fy(0.17), "pull direction", color=PALETTE[3],
        fontsize=16, fontweight="bold", rotation=90, va="center", ha="left")

# 探测方向 -z
ax.add_patch(FancyArrowPatch((fx(hx - 0.075), fy(ybot + 0.02)), (fx(hx - 0.075), fy(0.965)),
                             arrowstyle="-|>", mutation_scale=22, lw=2.6,
                             color="#5a5a5a", ls=(0, (4, 2.5)), zorder=6))
ax.text(fx(hx - 0.098), fy(0.86), "probe direction", color="#4a4a4a",
        fontsize=11.5, rotation=90, va="center", ha="right")

ann = [(0.10, 0.255, "upper leaflet, POPC",              PALETTE[0]),
       (0.10, 0.735, "lower leaflet, POPE and POPS",     PALETTE[2]),
       (0.70, 0.44,  "helix core\nresidues 7 to 24",     PALETTE[4]),
       (0.70, 0.545, "Y13 Y14 T15\nintramembrane polar patch", "#0b6b6b"),
       (0.62, 0.79,  "KRG at the cytoplasmic side",      "#8a2be2")]
for u, v, t, c in ann:
    ax.text(fx(u), fy(v), t, color=c, fontsize=12, fontweight="bold",
            ha="left", va="center",
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=c, lw=1.1, alpha=.9))

# 引线
for (xy, xytext, c) in [((0.555, 0.50),  (0.695, 0.45),  PALETTE[4]),
                        ((0.545, 0.535), (0.695, 0.545), "#0b6b6b"),
                        ((0.50,  0.735), (0.615, 0.785), "#8a2be2")]:
    ax.annotate("", xy=(fx(xy[0]), fy(xy[1])), xytext=(fx(xytext[0]), fy(xytext[1])),
                arrowprops=dict(arrowstyle="->", color=c, lw=1.6))

ax.set_title("Three dimensional view of the initial state",
             fontsize=17, fontweight="bold", pad=12)
plt.tight_layout()
plt.savefig(IMG, dpi=160, bbox_inches="tight")
plt.close()
print(f"annotated -> {IMG}")
