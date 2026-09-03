#!/bin/bash
# 正式 MD 过程动画的渲染作业。
# 注意:本片的几何靠 frame_change_pre 处理器逐帧更新,处理器**不会被存进 .blend**,
# 所以必须在同一个 Blender 进程里直接出帧,不能沿用"存 blend -> 另开进程渲染"的流水线。
# 并行靠 use_placeholder 占位:多个实例跑同一条命令,各渲各的帧,互不重复。
#   sbatch --gres=gpu:P100:1 render_md.slurm T3
#SBATCH --job-name=md_anim
#SBATCH --partition=gpuq
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --qos=bonus
#SBATCH --requeue
#SBATCH --open-mode=append
set -euo pipefail
SYSTEM="${1:-T3}"
_root() { local d="$1"; while [ "$d" != "/" ]; do [ -f "$d/.procar3-root" ] && { echo "$d"; return 0; }; d="$(dirname "$d")"; done; return 1; }
ROOT="$(_root "${SLURM_SUBMIT_DIR:-$PWD}")"
BASE="$ROOT/01-md_stimulation/md_animation"
mkdir -p "$BASE/log"
scontrol update JobId="$SLURM_JOB_ID" \
  StdOut="$BASE/log/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.out" \
  StdErr="$BASE/log/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.err" >/dev/null 2>&1 || true
cd "$BASE"
/vast/projects/callab_procar_boyue/tools/blender/blender -b -P script/md_scene.py -- \
  --system "$SYSTEM" --frames 360 --samples 96 --res 720x1280 --tile 0 \
  --out "$BASE/outfile/${SYSTEM}_frames"
echo "=== done: $SYSTEM ==="
