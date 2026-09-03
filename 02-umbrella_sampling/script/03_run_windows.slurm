#!/bin/bash
#SBATCH --job-name=us_win
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=log/%x_%A_%a.out
#SBATCH --error=log/%x_%A_%a.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/03_run_windows.slurm`.
#
# 伞形采样 Stage 03:一个 array 任务 = 一个窗口。从 SMD 路径抽帧 -> grompp -> 跑 30ns 固定伞。
#
# 先跑 03_setup_windows.sh 生成 windows.dat / umbrella.mdp。
# 提交(每体系一次,array 上限 = 窗口数-1;体系名用 --export 传):
#   NW=$(wc -l < .../03_umbrella_windows/T1/windows.dat)
#   sbatch --job-name=win_T1 --export=ALL,SYS=T1 --array=0-$((NW-1)) 03_run_windows.slurm
# 非bonus满时加 --qos=bonus;A30满时 --gres=gpu:P100:1。requeue 安全(-cpi 续跑)。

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
SYS=${SYS:?"必须传 SYS=T1|T2|T3|T4 (--export=ALL,SYS=T1)"}
i=$SLURM_ARRAY_TASK_ID

WDIR="$SCRATCH_US/03_umbrella_windows/$SYS"
INDIR=$(ls -d "$HOME_US"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
# 读第 i 个窗口(windows.dat 第 i+1 行:窗号 中心 SMD时刻ps)
read -r wi center tps <<< "$(sed -n "$((i+1))p" "$WDIR/windows.dat")"
W="$WDIR/win$(printf '%02d' "$i")"; mkdir -p "$W"; cd "$W"

module load gromacs/2024.2_CUDA12.4
# GPU offload:把约束/成键/积分也搬上 GPU -> 4核即达8核速度(基准实测,兼容 pull)
NT="${SLURM_CPUS_PER_TASK}"; GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntomp ${NT} -ntmpi 1"
echo "=== [$(date)] $SYS win$i 中心=$center nm (SMD t=$tps ps) on $(hostname); 重启=${SLURM_RESTART_COUNT:-0} ==="

if [ ! -f umbrella.gro ]; then
  # 1) 从 SMD 轨迹抽该窗口起始帧(去PBC)
  if [ ! -f start.gro ]; then
    printf "SOLU\nSystem\n" | gmx trjconv -s "$SCRATCH_US/02_smd/$SYS/smd.tpr" -f "$SCRATCH_US/02_smd/$SYS/smd.xtc" \
        -n "$INDIR/index.ndx" -dump "$tps" -pbc mol -center -o start.gro >/dev/null 2>&1
  fi
  # 2) grompp(固定伞;start=yes -> 参考=该帧的 COM 距离≈center;gen-vel 重生成速度)
  [ -f umbrella.tpr ] || gmx grompp -f "$WDIR/${MDP:-umbrella.mdp}" -o umbrella.tpr \
      -c start.gro -p "$INDIR/topol.top" -n "$WDIR/chain_index.ndx"
  # 3) mdrun 30ns(requeue 安全)
  cpi=""; [ -f umbrella.cpt ] && cpi="-cpi umbrella.cpt"
  gmx mdrun -deffnm umbrella ${GPU} -px pullx.xvg -pf pullf.xvg ${cpi}
fi
echo "=== [$(date)] $SYS win$i 完成。pullf.xvg 供 WHAM。 ==="
