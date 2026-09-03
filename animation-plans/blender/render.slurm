#!/bin/bash
# GPU 上渲染整段动画并直接编码 —— 集群没装 ffmpeg,用 Blender 自带的 ffmpeg 出片
# Render the full clip on a GPU node. The cluster has no standalone ffmpeg;
# Blender's bundled ffmpeg does the encoding, so no extra dependency.
#
#   sbatch render.slurm 4x3            # T1 静态模型
#   sbatch render.slurm 4x3 T3 traj_T3.npz   # T3 真实轨迹
#SBATCH --job-name=procar_anim
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --qos=bonus
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail

ASPECT="${1:-4x3}"
SYSTEM="${2:-T1}"
TRAJ="${3:-}"

_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    [ -f "$dir/.procar3-root" ] && { echo "$dir"; return 0; }
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2
  return 1
}
PROJECT_ROOT="$(_find_project_root "${SLURM_SUBMIT_DIR:-$PWD}")"
BLENDER=/vast/projects/callab_procar_boyue/tools/blender/blender
SCRIPT_DIR="$PROJECT_ROOT/animation-plans/blender"
OUT="$PROJECT_ROOT/animation-plans/renders/${SYSTEM}_${ASPECT}"
LOG_DIR="$PROJECT_ROOT/animation-plans/log"
mkdir -p "$OUT" "$LOG_DIR"
scontrol update JobId="$SLURM_JOB_ID" \
  StdOut="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.out" \
  StdErr="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.err" >/dev/null 2>&1 || true

cd "$SCRIPT_DIR"

# 1) 逐帧渲染成 16-bit PNG(后期与编码都要在高位深上做,否则暗部色带无解)
TRAJ_ARG=""; [ -n "$TRAJ" ] && TRAJ_ARG="--traj $SCRIPT_DIR/$TRAJ"
"$BLENDER" -b -P build_scene.py -- --aspect "$ASPECT" --system "$SYSTEM" --frames 192 \
  --out "$OUT" $TRAJ_ARG --save-blend "$OUT/scene.blend"
# use_overwrite=False + use_placeholder=True:被抢占重排后跳过已完成的帧,从断点续渲
"$BLENDER" -b "$OUT/scene.blend" \
  --python-expr "import bpy; r=bpy.context.scene.render; r.use_overwrite=False; r.use_placeholder=True" \
  -o "$OUT/frame_" -F PNG -s 1 -e 192 -a

# 2) 用 Blender 内置 ffmpeg 编码 MP4(H.264 / yuv420p / faststart)
"$BLENDER" -b -P encode.py -- --frames-dir "$OUT" --aspect "${SYSTEM}_${ASPECT}"
cp -f "$SCRIPT_DIR/slurm-${SLURM_JOB_ID}.out" "$LOG_DIR/" 2>/dev/null || true
echo "=== done: $OUT ==="
