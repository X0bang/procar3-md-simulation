#!/bin/bash
# 校验 -> 补渲坏帧 -> 再校验 -> 标注 -> 编码。
# 坏帧成因:bonus QOS 被抢占时 PNG 正写到一半 —— use_placeholder 只防重复渲,
# 不保证写入原子性。所以必须逐帧真正解码,光数文件数和查零字节抓不到。
set -uo pipefail
cd "$(dirname "$0")/.."
PY=~/.conda/envs/md_env/bin/python3
BL=/vast/projects/callab_procar_boyue/tools/blender/blender
W=${W:-720}; H=${H:-1280}

bad_list() {
  $PY - "$W" "$H" <<'PYEOF'
from PIL import Image
from pathlib import Path
import sys
w,h=int(sys.argv[1]),int(sys.argv[2])
for f in sorted(Path("outfile/T3_frames").glob("frame_*.png")):
    try:
        im=Image.open(f); im.load()
        if im.size!=(w,h): print(f)
    except Exception: print(f)
PYEOF
}

for attempt in 1 2 3; do
  BAD=$(bad_list)
  N=$(printf '%s\n' "$BAD" | grep -c . || true)
  echo "[repair] 第 $attempt 轮:坏帧 $N"
  [ "$N" -eq 0 ] && break
  printf '%s\n' "$BAD" | grep . | xargs -r rm -f
  J=$(sbatch --gres=gpu:P100:1 --parsable script/render_md.slurm T3)
  echo "[repair] 补渲作业 $J"
  while squeue -j "$J" -h -o "%T" 2>/dev/null | grep -q .; do sleep 30; done
done

BAD=$(bad_list); N=$(printf '%s\n' "$BAD" | grep -c . || true)
if [ "$N" -ne 0 ]; then echo "[repair] 仍有 $N 坏帧,放弃"; exit 1; fi
echo "[repair] 全部帧解码通过"

$PY script/annotate.py --system T3 2>&1 | tail -1
$BL -b -P ../../animation-plans/blender/encode.py -- \
   --frames-dir outfile/T3_annotated --aspect T3_md --fps 30 2>&1 | grep -E "^\[out\]|Error"
mv -f outfile/T3_annotated/procar3_T3_md.mp4 outfile/procar3_T3_md_process.mp4
echo "FINAL $(du -h outfile/procar3_T3_md_process.mp4 | cut -f1) $(date)"
