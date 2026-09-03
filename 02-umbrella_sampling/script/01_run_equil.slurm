#!/bin/bash
#SBATCH --job-name=us_equil
#SBATCH --account=wehi
# 默认不指定 QOS → 走非bonus(gpgpu,不可被抢占,每用户≤8卡)。
# 仅当非bonus的8卡额度不够、需要>8卡时,提交加 --qos=bonus 覆盖(bonus 可被抢占,靠下面的续跑安全兜底)。
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=1-4
#SBATCH --output=log/equil_%A_%a.out
#SBATCH --error=log/equil_%A_%a.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/01_run_equil.slurm`.
#
# 伞形采样第 1 步:新 11 nm 大盒子 min -> 6步平衡 -> ~30 ns NPT relax(每体系一个 array 任务)。
#
# 默认非bonus(≤8卡、不可被抢占);只有非bonus额度不够才用 --qos=bonus 突破到 bonus(a30<=28 等)。
# ⚠️ bonus 可被 normal/gpu_large_mgr/gpu_cryosparc 抢占并 requeue —— 故本脚本做了断点续跑安全:
#    被踢下线重排后,--requeue 让任务用同一 JobID 从头重跑本脚本;已完成阶段(.gro 存在)直接跳过,
#    进行中的阶段用 -cpi 从最近 checkpoint(默认每 15 min 落盘)续算,不丢已算的部分。
#
# 提交:  sbatch run_equil.slurm                 # 四体系,非bonus(额度够时)
#         sbatch --array=3 run_equil.slurm       # 只跑 T3
#         sbatch --qos=bonus run_equil.slurm     # 非bonus满了才这样突破8卡
# A30 排满时改跑 P100:  sbatch --gres=gpu:P100:1 run_equil.slurm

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
RELAX_NS=30                                    # relax 时长(ns);pause 关卡不收敛可再续

SYSTEMS=(_ T1 T2 T3 T4)
SYS=${SYSTEMS[$SLURM_ARRAY_TASK_ID]}
INDIR=$(ls -d "$HOME_US"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
WORK="$SCRATCH_US/01_equilibration/$SYS"
mkdir -p "$WORK"; cd "$WORK"

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] ${SYS} on $(hostname); 重启次数=${SLURM_RESTART_COUNT:-0} ==="

# 断点续跑安全的 mdrun:.gro 已存在=已完成→跳过;否则 grompp(缺 tpr 才做)+ mdrun(有 cpt 就 -cpi 续)
run_md () {
  local deffnm=$1 mdp=$2 conf=$3 refc=${4:-} extra=${5:-$GPU}
  if [ -f "${deffnm}.gro" ]; then echo "  [skip] ${deffnm} 已完成"; return 0; fi
  if [ ! -f "${deffnm}.tpr" ]; then
    if [ -n "$refc" ]; then
      gmx grompp -f "$mdp" -o "${deffnm}.tpr" -c "$conf" -r "$refc" -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
    else
      gmx grompp -f "$mdp" -o "${deffnm}.tpr" -c "$conf" -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
    fi
  fi
  local cpi=""; [ -f "${deffnm}.cpt" ] && cpi="-cpi ${deffnm}.cpt"
  gmx mdrun -deffnm "${deffnm}" ${extra} ${cpi}
}

# 最小化(CPU 线程即可,不上 GPU offload,与原 run_md.slurm 一致)
run_md step6.0_minimization "$INDIR/step6.0_minimization.mdp" \
       "$INDIR/step5_input.gro" "$INDIR/step5_input.gro" "-ntomp ${NT} -ntmpi 1"

# 6 步平衡(-r 始终指向 step5_input)
prev=step6.0_minimization
for s in 1 2 3 4 5 6; do
  run_md step6.${s}_equilibration "$INDIR/step6.${s}_equilibration.mdp" \
         "${prev}.gro" "$INDIR/step5_input.gro"
  prev=step6.${s}_equilibration
done

# ~30 ns relax(由 build 的 step7_production.mdp 派生,仅改 nsteps;幂等生成)
RELAX_STEPS=$(python3 -c "print(int(${RELAX_NS}*1000/0.002))")
[ -f step7_relax.mdp ] || \
  sed "s/^nsteps.*/nsteps                  = ${RELAX_STEPS}    ;; ${RELAX_NS} ns relax/" \
      "$INDIR/step7_production.mdp" > step7_relax.mdp
run_md step7_relax step7_relax.mdp step6.6_equilibration.gro ""

# 关键结果拷回 home(scratch 会被清理)
DEST="$HOME_US/01_equilibration/ref/$SYS"; mkdir -p "$DEST"
cp -f step6.6_equilibration.gro "$DEST/" 2>/dev/null || true
cp -f step7_relax.gro "$DEST/step7_relax_final.gro" 2>/dev/null || true
cp -f step7_relax.tpr "$DEST/" 2>/dev/null || true

echo "=== [$(date)] ${SYS} 平衡完成 -> $DEST(下一步 SMD 前请人工核验收敛)==="
