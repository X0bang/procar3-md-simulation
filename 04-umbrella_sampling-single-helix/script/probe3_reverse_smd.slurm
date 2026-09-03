#!/bin/bash
#SBATCH --job-name=p3_rev
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=2
#SBATCH --output=log/p3rev_%A_%a.out
#SBATCH --error=log/p3rev_%A_%a.err
#
# 迟滞检验 阶段1:**反向 SMD**(从膜外拉回膜心),为反向窗口生成路径。
#
# 为什么做(见 05_analysis/FINDING_2026-07-27_no_plateau.md「探测1结果」节末):
#   实测 PMF 终点 47-52 kcal/mol,而 Gumbart 2018 用 CHARMM36 实测 polyLeu 是
#   −1.23 kcal/mol/残基 ⇒ 30 个 Leu 的天花板约 37 kcal/mol。我们的序列没那么疏水,
#   却超出了这个「全亮氨酸」上限 ⇒ 多出来的部分很可能是**残余非平衡功**。
#   正反拉是唯一能区分「病在采样/迟滞」与「病在终态定义」的实验,而这两者的
#   修法与工期差一个数量级。
#
# ⚠️ 速率必须与正向 SMD **完全相同**(0.0005 nm/ps),参考组也保持 LOWP 不变。
#    否则就把「方向」和「速率」两个变量混在一起,结果无法归因。唯一的差别是 rate 的符号。
#
# 反向:从正向 SMD 末态(T2 坐标 4.587 nm)拉回到 ~2.0 nm(= 窗口最内侧中心)。
#    位移 2.6 nm @ 0.0005 nm/ps = 5200 ps。
#    坐标全程 2.0-4.6 nm,远离零点,不踩 `distance` 几何的过零折叠。
#
# 提交: bash script/submit.sh script/probe3_reverse_smd.slurm

set -euo pipefail
_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    [ -f "$dir/.procar3-root" ] && { echo "$dir"; return 0; }
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2; return 1
}
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then SCRIPT_DIR="$SLURM_SUBMIT_DIR"
else SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; fi
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
US_DIR="$PROJECT_ROOT/04-umbrella_sampling-single-helix"

RATE=0.0005          # 与正向完全相同;方向靠符号
BACK_NM=2.6          # 从 SMD 末态往回拉的距离

SYSTEMS=(_ T1 T2 T3 T4)
SYS=${SYSTEMS[$SLURM_ARRAY_TASK_ID]}

INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
FWD="$US_DIR/02_smd/$SYS"
WORK="$US_DIR/07_hysteresis/$SYS/rev_smd"; mkdir -p "$WORK"; cd "$WORK"

[ -f "$FWD/smd.gro" ] || { echo "❌ ${SYS}: 正向 SMD 末态不存在"; exit 1; }

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] 反向 SMD ${SYS} on $(hostname); 重启=${SLURM_RESTART_COUNT:-0} ==="

# 复用正向的 index(HELIXCORE + LOWP),保证两个方向用**同一个**反应坐标定义
cp -n "$FWD/pull_index.ndx" . 2>/dev/null || true
[ -f pull_index.ndx ] || { echo "❌ 正向 pull_index.ndx 不存在"; exit 1; }

NSTEPS=$(python3 -c "print(int($BACK_NM/$RATE/0.002))")
if [ ! -f rev.mdp ]; then
  # 直接改正向的 smd.mdp:只翻转 rate 的符号、改步数。其余逐字不动。
  sed -e "s/^nsteps.*/nsteps                  = ${NSTEPS}    ;; ${BACK_NM} nm 反向 @ ${RATE} nm\/ps/" \
      -e "s/^pull-coord1-rate.*/pull-coord1-rate        = -${RATE}      ;; 负号 = 往膜心拉/" \
      "$FWD/smd.mdp" > rev.mdp
  grep -q '^pull-coord1-rate *= *-' rev.mdp || { echo "❌ rate 符号没改成功"; exit 1; }
fi

if ! { [ -f rev.gro ] && grep -q "Finished mdrun" rev.log 2>/dev/null; }; then
  if [ ! -f rev.tpr ]; then
    gmx grompp -f rev.mdp -o rev.tmp.tpr -c "$FWD/smd.gro" \
               -p "$INDIR/topol.top" -n pull_index.ndx 2>&1 | tee grompp.log
    [ -f rev.tmp.tpr ] || { echo "❌ grompp 失败"; exit 1; }
    mv rev.tmp.tpr rev.tpr
    D0=$(grep -A3 "Pull group  natoms" grompp.log | awk '$1==2{print $4}' | head -1)
    echo "  反向起始坐标 = ${D0} nm(应≈正向末端 4.58,预期 4.3-4.8)"
    [ -n "$D0" ] && { awk -v d="$D0" 'BEGIN{exit !(d+0>4.3 && d+0<4.8)}' \
      || { echo "❌ 起始坐标 ${D0} 不在预期,停下人工确认"; exit 1; }; }
  fi
  cpi=""
  if   [ -f rev.cpt ];      then cpi="-cpi rev.cpt"
  elif [ -f rev_prev.cpt ]; then cpi="-cpi rev_prev.cpt"; fi
  # ⚠️ 完成判据必须是 .gro 存在(-maxh / SIGTERM 都会打印 "Finished mdrun" 但不写 .gro)
  gmx mdrun -deffnm rev ${GPU} -px pullx.xvg -pf pullf.xvg ${cpi} -cpt 2 -maxh 7.5
fi

echo "=== [$(date)] 反向 SMD ${SYS} 完成 ==="
awk '!/^[#@]/&&NF>=2{if(NR<20)a=$2; b=$2} END{printf "    反应坐标 %.3f -> %.3f nm(应覆盖 4.5 -> 2.0)\n", a, b}' pullx.xvg
awk '!/^[#@]/&&NF>=2{if($2<m)m=$2; if($2>M)M=$2} END{printf "    力区间 %.0f .. %.0f kJ/mol/nm\n", m, M}' pullf.xvg
