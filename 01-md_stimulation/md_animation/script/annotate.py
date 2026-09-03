#!/usr/bin/env python3
"""
给渲染帧加时间戳、标题、图例、进度条(PIL 后期合成)。
Overlay timestamp / title / legend / progress bar onto the rendered frames.

文字不在 Blender 里烧:PIL 排版可控得多,改字不用重渲。

    ~/.conda/envs/md_env/bin/python3 annotate.py --system T3
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib


def find_root(p: Path) -> Path:
    for q in [p, *q_parents(p)]:
        if (q / ".procar3-root").exists():
            return q
    raise RuntimeError("找不到 .procar3-root")


def q_parents(p):
    return list(p.parents)


ap = argparse.ArgumentParser()
ap.add_argument("--system", default="T3")
ap.add_argument("--frames-dir", default=None)
ap.add_argument("--out-dir", default=None)
args = ap.parse_args()

ROOT = find_root(Path(__file__).resolve().parent)
BASE = ROOT / "01-md_stimulation" / "md_animation"
SRC = Path(args.frames_dir) if args.frames_dir else BASE / "outfile" / f"{args.system}_frames"
DST = Path(args.out_dir) if args.out_dir else BASE / "outfile" / f"{args.system}_annotated"
DST.mkdir(parents=True, exist_ok=True)

Z = np.load(BASE / "infile" / f"mdfull_{args.system}.npz")
TIME = Z["time_ns"]

FDIR = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
F_TITLE = ImageFont.truetype(str(FDIR / "DejaVuSans-Bold.ttf"), 15)
F_TIME = ImageFont.truetype(str(FDIR / "DejaVuSansMono-Bold.ttf"), 16)
F_LEG = ImageFont.truetype(str(FDIR / "DejaVuSans.ttf"), 12)

INK = (38, 51, 63)
MUTE = (110, 126, 138)
# 只保留必要项:标题 / 时间进度 / 三条链。脂质、水、离子靠画面本身与正文交代。
LEGEND = [("#0F3C5C", "Chain A"), ("#2E7BA8", "Chain B"), ("#6FB3D2", "Chain C")]

frames = sorted(SRC.glob("frame_*.png"))
if not frames:
    raise SystemExit(f"no frames in {SRC}")
print(f"[in] {len(frames)} frames from {SRC}")

for i, fp in enumerate(frames):
    # 帧号必须从文件名解析(frame_0100.png -> 第 100 帧 -> 索引 99),
    # 不能用目录枚举序号 —— 少一帧就会让整段时间戳错位。
    fno = int(fp.stem.split("_")[-1])
    ti = min(max(fno - 1, 0), len(TIME) - 1)
    im = Image.open(fp).convert("RGB")
    W, H = im.size
    d = ImageDraw.Draw(im)

    t = float(TIME[ti])
    tmax = float(TIME[-1])
    narrow = W < 1000                       # 竖幅 720 宽:一行排不下,改两行
    xl = int(W * 0.075)
    xr = W - xl

    if narrow:
        y1 = int(H * 0.936)                 # 第一行:标题 + 时间
        y2 = int(H * 0.966)                 # 第二行:进度条 + 图例
        d.text((xl, y1 - 8), f"proCAR {args.system}", font=F_TITLE, fill=INK)
        tstr = f"{t:.1f} / {tmax:.0f} ns"
        d.text((xr - d.textlength(tstr, font=F_TIME), y1 - 7), tstr, font=F_TIME, fill=INK)

        lab_w = [d.textlength(l, font=F_LEG) for _, l in LEGEND]
        leg_w = sum(w + 9 + 12 + 12 for w in lab_w) - 12
        lx = xr - leg_w
        for (col, lab), w in zip(LEGEND, lab_w):
            d.ellipse([lx, y2 - 2, lx + 9, y2 + 7], fill=col, outline=(150, 165, 178))
            d.text((lx + 12, y2 - 5), lab, font=F_LEG, fill=MUTE)
            lx += 9 + 12 + w + 12
        bx0, bx1 = xl, min(xl + 160, lx - leg_w - 20 if False else xr - leg_w - 22)
        if bx1 > bx0 + 40:
            d.rounded_rectangle([bx0, y2 + 1, bx1, y2 + 5], radius=2, fill=(206, 218, 227))
            frac = 0.0 if tmax <= 0 else t / tmax
            d.rounded_rectangle([bx0, y2 + 1, bx0 + max(3, int((bx1 - bx0) * frac)), y2 + 5],
                                radius=2, fill=(46, 123, 168))
    else:
        y = int(H * 0.905)
        d.text((xl, y - 8), f"proCAR {args.system}", font=F_TITLE, fill=INK)
        lab_w = [d.textlength(l, font=F_LEG) for _, l in LEGEND]
        leg_w = sum(w + 9 + 14 + 16 for w in lab_w) - 16
        lx = xr - leg_w
        for (col, lab), w in zip(LEGEND, lab_w):
            d.ellipse([lx, y - 3, lx + 9, y + 6], fill=col, outline=(150, 165, 178))
            d.text((lx + 14, y - 6), lab, font=F_LEG, fill=MUTE)
            lx += 9 + 14 + w + 16
        tstr = f"{t:.1f} / {tmax:.0f} ns"
        tw = d.textlength(tstr, font=F_TIME)
        tx = xr - leg_w - 30 - tw
        d.text((tx, y - 7), tstr, font=F_TIME, fill=INK)
        bx0 = xl + 106
        bx1 = min(bx0 + 200, tx - 22)
        if bx1 > bx0 + 40:
            d.rounded_rectangle([bx0, y, bx1, y + 4], radius=2, fill=(206, 218, 227))
            frac = 0.0 if tmax <= 0 else t / tmax
            d.rounded_rectangle([bx0, y, bx0 + max(3, int((bx1 - bx0) * frac)), y + 4],
                                radius=2, fill=(46, 123, 168))

    im.save(DST / fp.name)
    if i % 60 == 0:
        print(f"  {i}/{len(frames)}")

print(f"[out] {DST}")
