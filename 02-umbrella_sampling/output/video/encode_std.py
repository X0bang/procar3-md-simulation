#!/usr/bin/env python3
"""
用 Blender 自带的 ffmpeg 把 PNG 序列编码成 MP4 / WebM。
集群上没有独立 ffmpeg,所以走 Blender 的视频序列器,不引入新依赖。

    blender -b -P encode.py -- --frames-dir <dir> --aspect 4x3
"""
import argparse
import sys
from pathlib import Path

import bpy

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("--frames-dir", required=True)
ap.add_argument("--aspect", default="4x3")
ap.add_argument("--fps", type=int, default=30)
ap.add_argument("--container", choices=["MPEG4", "WEBM"], default="MPEG4")
args = ap.parse_args(argv)

d = Path(args.frames_dir)
frames = sorted(d.glob("frame_*.png"))
if not frames:
    raise SystemExit(f"no frames in {d}")

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene
# --- 关键修复:Blender 4.x 默认 AgX 会冲淡 PNG,设 Standard 原样直通 ---
try:
    sc.view_settings.view_transform = "Standard"
    sc.view_settings.look = "None"
except Exception as e:
    print("view_transform set failed:", e)
sc.render.fps = args.fps
sc.frame_start, sc.frame_end = 1, len(frames)
sc.sequence_editor_create()
# Blender 4.4 起 SequenceEditor.sequences 改名为 .strips,旧名可能已移除 -> 两个都试
se = sc.sequence_editor
holder = getattr(se, "strips", None) or se.sequences
strip = holder.new_image("frames", str(frames[0]), 1, 1)
for f in frames[1:]:
    strip.elements.append(f.name)

img = bpy.data.images.load(str(frames[0]))
sc.render.resolution_x, sc.render.resolution_y = img.size
sc.render.image_settings.file_format = "FFMPEG"
ff = sc.render.ffmpeg
if args.container == "MPEG4":
    ff.format = "MPEG4"
    ff.codec = "H264"
    ff.constant_rate_factor = "HIGH"     # ~CRF 18-20,给暗部色带留余量
    ff.ffmpeg_preset = "GOOD"
    ff.gopsize = 12
    out = d / f"procar3_{args.aspect}.mp4"
else:
    ff.format = "WEBM"
    ff.codec = "WEBM"
    out = d / f"procar3_{args.aspect}.webm"
ff.audio_codec = "NONE"
sc.render.filepath = str(out)
bpy.ops.render.render(animation=True)
print(f"[out] {out}")
