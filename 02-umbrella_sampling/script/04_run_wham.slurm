#!/bin/bash
#SBATCH --job-name=us_wham
#SBATCH --account=wehi
#SBATCH --partition=regular
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=log/%x_%j.out
#SBATCH --error=log/%x_%j.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/04_run_wham.slurm`.
#
# 伞形采样 Stage 04:gmx wham 合并某体系全部窗口 -> PMF。
# 用 dependency(afterok:窗口三数组)自动在窗口跑完后触发。CPU 作业(regular 分区)。
# 提交: sbatch --job-name=wham_T2 --dependency=afterok:<T2三数组id> --export=ALL,SYS=T2 04_run_wham.slurm
set -euo pipefail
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
HOME_US="$PROJECT_ROOT/02-umbrella_sampling"
SCRATCH_US="$PROJECT_ROOT/02-umbrella_sampling"
SYS=${SYS:?"传 SYS=T1..T4"}
WDIR="$SCRATCH_US/03_umbrella_windows/$SYS"
OUT="$HOME_US/04_wham/$SYS"; mkdir -p "$OUT"
module load gromacs/2024.2_CUDA12.4

# 收集所有 有 tpr + 非空 pullf 的窗口(按窗号排序,tpr/pullf 一一对应)
: > "$OUT/tpr.dat"; : > "$OUT/pullf.dat"
for w in $(ls -d "$WDIR"/win*/ | sort); do
  [ -f "$w/umbrella.tpr" ] || continue
  [ -s "$w/pullf.xvg" ] || continue                  # 存在且非空
  grep -qvE '^[#@]' "$w/pullf.xvg" || continue        # 有数据行
  echo "$w/umbrella.tpr"  >> "$OUT/tpr.dat"
  echo "$w/pullf.xvg"     >> "$OUT/pullf.dat"
done
N=$(wc -l < "$OUT/tpr.dat")
echo "=== [$(date)] WHAM $SYS: $N 个窗口 ==="

# -b 5000: 丢弃每窗前 5 ns 平衡;bootstrap 误差
gmx wham -it "$OUT/tpr.dat" -if "$OUT/pullf.dat" \
    -o "$OUT/pmf.xvg" -hist "$OUT/histo.xvg" -bsres "$OUT/bsprofile.xvg" \
    -unit kJ -nBootstrap 100 -bs-method b-hist -b 5000

echo "=== [$(date)] WHAM $SYS 完成 -> $OUT/pmf.xvg (+ histo.xvg 重叠图, bsprofile.xvg 误差) ==="
