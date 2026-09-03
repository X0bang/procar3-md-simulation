#!/bin/bash
# 并行填帧 worker:多个实例指向同一输出目录,靠 Blender 的 placeholder 机制自动分工
# (use_placeholder=True + use_overwrite=False = 渲染农场模式,谁先占位谁渲,别人跳过)。
# 只渲帧,不做编码 —— 编码由主作业统一负责,避免多个实例抢着写同一个 mp4。
#   sbatch --gres=gpu:P100:1 render_worker.slurm <renders子目录>
#SBATCH --job-name=procar_wk
#SBATCH --partition=gpuq
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --qos=bonus
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    [ -f "$dir/.procar3-root" ] && { echo "$dir"; return 0; }
    dir="$(dirname "$dir")"
  done
  echo "ERROR: project root not found" >&2; return 1
}
PROJECT_ROOT="$(_find_project_root "${SLURM_SUBMIT_DIR:-$PWD}")"
OUT="$PROJECT_ROOT/animation-plans/renders/${1:?need renders subdir}"
/vast/projects/callab_procar_boyue/tools/blender/blender -b "$OUT/scene.blend" \
  --python-expr "import bpy; r=bpy.context.scene.render; r.use_overwrite=False; r.use_placeholder=True" \
  -o "$OUT/frame_" -F PNG -s 1 -e 192 -a
echo "=== worker done: $OUT ==="
