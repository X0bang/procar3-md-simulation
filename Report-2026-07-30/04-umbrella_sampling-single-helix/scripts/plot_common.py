"""图形样式:项目统一约定(见 proCAR3_v1/CLAUDE.md "Notebook conventions")。

- 调色板按列表顺序在所有图中一致使用
- 字体依次回退 Arial -> Liberation Sans -> DejaVu Sans(集群没装真 Arial)
- 图内文字一律英文
- 标题必须简短且**不含括号**;单位/n/条件放轴标签或正文
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.font_manager as fm

PALETTE = ["#2878B5", "#9AC9DB", "#F8AC8C", "#C82423", "#FF8884"]

_avail = {f.name for f in fm.fontManager.ttflist}
for _f in ["Arial", "Liberation Sans", "DejaVu Sans"]:
    if _f in _avail:
        plt.rcParams["font.family"] = _f
        break
plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
})


def rd(path):
    """读 GROMACS .xvg,返回 (x, y),丢掉 NaN。"""
    a = np.array([[float(v) for v in l.split()]
                  for l in open(path)
                  if l[0] not in "#@" and len(l.split()) >= 2])
    x, y = a[:, 0], a[:, 1]
    m = ~np.isnan(y)
    return x[m], y[m]
