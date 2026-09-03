#!/bin/bash
#SBATCH --job-name=bench
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=log/%x_%j.out
#SBATCH --error=log/%x_%j.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/bench_gpu.slurm`.
#
# GPU 性能基准:T1 体系跑 最小化 + 6步平衡 + 200ps production,读 gmx 的 ns/day。
# 三种卡各提交一次(--gres 和 CARD 标签在命令行覆盖):
#   sbatch --gres=gpu:P100:1 --job-name=bench_P100 --export=ALL,CARD=P100 bench_gpu.slurm
#   sbatch --gres=gpu:A30:1  --job-name=bench_A30  --export=ALL,CARD=A30  bench_gpu.slurm
#   sbatch --gres=gpu:A100:1 --job-name=bench_A100 --export=ALL,CARD=A100 bench_gpu.slurm
# 跑在 scratch/bench/T1_<CARD>/,不碰正式 equil。flags 与正式 run_equil.slurm 一致。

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
CARD=${CARD:?"必须传 CARD=P100|A30|A100 (--export=ALL,CARD=...)"}
SYS=T1

INDIR=$(ls -d "$HOME_US"/CHARRM-GUI-SMD/${SYS}-charmm-gui-*/gromacs)
WORK="$SCRATCH_US/bench/${SYS}_${CARD}"
rm -rf "$WORK"; mkdir -p "$WORK"; cd "$WORK"

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] CARD=$CARD host=$(hostname) NT=$NT ==="
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

# ---------- 最小化 ----------
gmx grompp -f "$INDIR/step6.0_minimization.mdp" -o em.tpr \
    -c "$INDIR/step5_input.gro" -r "$INDIR/step5_input.gro" \
    -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
gmx mdrun -deffnm em -ntomp "${NT}" -ntmpi 1

# ---------- 6 步平衡 ----------
prev=em
for s in 1 2 3 4 5 6; do
    gmx grompp -f "$INDIR/step6.${s}_equilibration.mdp" -o eq${s}.tpr \
        -c ${prev}.gro -r "$INDIR/step5_input.gro" \
        -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
    gmx mdrun -deffnm eq${s} ${GPU}
    prev=eq${s}
done

# ---------- production 吞吐基准(200 ps,-resethway 排除预热/负载均衡) ----------
sed 's/^nsteps.*/nsteps                  = 100000     ;; 200 ps bench/' \
    "$INDIR/step7_production.mdp" > bench_prod.mdp
gmx grompp -f bench_prod.mdp -o bench_prod.tpr -c eq6.gro \
    -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
gmx mdrun -deffnm bench_prod ${GPU} -resethway

# ---------- 汇总各阶段 ns/day ----------
echo ""
echo "================ PERFORMANCE SUMMARY (CARD=$CARD, host=$(hostname)) ================"
for f in eq1 eq2 eq3 eq4 eq5 eq6 bench_prod; do
    perf=$(grep -h "Performance:" ${f}.log 2>/dev/null | awk '{print $2" ns/day"}')
    printf "  %-12s %s\n" "$f" "${perf:-NA}"
done
echo "  (eq6 = step6.6 类生产条件; bench_prod = 无约束生产,最能代表 relax/SMD/US 吞吐)"
echo "======================================================================================"
echo "=== [$(date)] $CARD done ==="
