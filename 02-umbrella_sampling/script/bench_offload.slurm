#!/bin/bash
#SBATCH --job-name=bench_off
#SBATCH --account=wehi
#SBATCH --qos=bonus
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=log/%x_%j.out
#SBATCH --error=log/%x_%j.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/bench_offload.slurm`.
#
# GPU-offload 基准:复用 T1 win00 umbrella.tpr,测不同 offload 组合的 ns/day + pull 兼容性。
# LAB 决定 offload 标志;核数用 --cpus-per-task 给。提交见文件末尾注释。
set -uo pipefail
_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    if [ -f "$dir/.procar3-root" ]; then
      echo "$dir"
      return 0
    fi
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2
  return 1
}
# ⚠️ sbatch 会把脚本**复制到计算节点的 spool 目录**(/var/spool/slurmd/jobN/slurm_script)
#    再执行,所以 ${BASH_SOURCE[0]} 指向的是那份副本 —— 从它向上永远找不到 .procar3-root,
#    配合 set -euo pipefail 会让作业一启动就退出。实测确认过(job 28928354)。
#    因此在 SLURM 环境下必须用 SLURM_SUBMIT_DIR;非 SLURM(手动跑)才回退到 BASH_SOURCE。
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
  SCRIPT_DIR="$SLURM_SUBMIT_DIR"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
SCRATCH="$PROJECT_ROOT/02-umbrella_sampling"
LAB=${LAB:?"传 LAB"}
TPR=$SCRATCH/03_umbrella_windows/T1/win00/umbrella.tpr
case "$LAB" in
  c16|c8)   EXTRA="" ;;
  bonded8)  EXTRA="-bonded gpu" ;;
  up8|up4)  EXTRA="-bonded gpu -update gpu" ;;
  *)        EXTRA="" ;;
esac
W=$SCRATCH/bench_off/$LAB; rm -rf "$W"; mkdir -p "$W"; cd "$W"
module load gromacs/2024.2_CUDA12.4
NT=${SLURM_CPUS_PER_TASK}
echo "=== LAB=$LAB NCPU=$NT EXTRA='$EXTRA' host=$(hostname) ==="
gmx mdrun -s "$TPR" -deffnm bench -nsteps 50000 -resethway \
    -nb gpu -pme gpu $EXTRA -ntomp "$NT" -ntmpi 1 -px px.xvg -pf pf.xvg 2>run.err || true
perf=$(grep 'Performance:' bench.log 2>/dev/null | awk '{print $2}')
if [ -n "$perf" ]; then
  echo "=== RESULT $LAB (NCPU=$NT, EXTRA='$EXTRA'): $perf ns/day ==="
else
  echo "=== RESULT $LAB: 失败/不兼容。原因: ==="
  grep -iE 'not supported|incompatible|error|fatal|cannot' run.err | head -5
fi
