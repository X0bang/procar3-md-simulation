#!/bin/bash
#SBATCH --job-name=rev_win
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=1-12:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=log/revwin_%x_%A_%a.out
#SBATCH --error=log/revwin_%x_%A_%a.err
#
# Stage 03:伞形采样窗口。每个 array 任务 = 一个窗口,50 ns。
#
# 资源配置依据 —— script/bench_window.slurm 实测(A30,平衡后构象,**带 pull code**,
# 3 次重复、打乱顺序、-resethway 排除启动开销,标准差仅 0.1-0.2 ns/day):
#     --cpus-per-task  物理核   -bonded gpu    默认      计费/小时
#           2            1       69.5          33.1         6
#           4            2       80.4          62.4         8     <- 选这个
#           8            4       86.4          87.8        12
#   -bonded gpu 在核少时是决定性的(1 物理核 +110%),核多时反而略负 ——
#   符合 GROMACS 文档:核多时 CPU 算 bonded 与 GPU 重叠是免费的,搬走只会拉长 GPU 关键路径。
#   4 核拿到 92% 峰值速度、只花 8 核配置 73% 的钱;4→8 是多花 4628 单位只省 5.5 GPU-天。
#   内存实测 MaxRSS 295-443 MB,1G 留 ~3 倍余量(2G 会让内存占到账单 40%)。
#
# 提交(体系逐个来,%N 控制并发,别一次把卡占满):
#   N=$(wc -l < 03_umbrella_windows/T1/windows.dat)   # 从项目内 04-umbrella_sampling-single-helix/ 运行
#   bash script/submit.sh script/03_run_windows.slurm --export=ALL,SYS=T1 --array=0-$((N-1))%6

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
#    配合 set -euo pipefail 会让作业一启动就退出。实测确认过。
#    因此在 SLURM 环境下必须用 SLURM_SUBMIT_DIR;非 SLURM(手动跑)才回退到 BASH_SOURCE。
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
  SCRIPT_DIR="$SLURM_SUBMIT_DIR"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
US_DIR="$PROJECT_ROOT/04-umbrella_sampling-single-helix"
: "${SYS:?必须通过 --export=ALL,SYS=T1 指定体系}"
WIN=${SLURM_ARRAY_TASK_ID}

INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
WDIR="$US_DIR/07_hysteresis/$SYS/windows"
RUN="$WDIR/win${WIN}"; mkdir -p "$RUN"; cd "$RUN"

read -r _ CENTER _ < <(awk -v w="$WIN" '$1==w' "$WDIR/windows.dat")
[ -n "${CENTER:-}" ] || { echo "❌ ${SYS} 窗口 ${WIN} 不在 windows.dat 里"; exit 1; }

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -bonded gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] ${SYS} 窗口 ${WIN} @ ${CENTER} nm on $(hostname); 重启=${SLURM_RESTART_COUNT:-0} ==="

# ⚠️ 完成判据必须是 **.gro 存在**(可选再加日志确认),**绝不能只看 "Finished mdrun"。**
#    集群实测(GROMACS 2024.2):
#      -maxh 触发   -> 日志有 "Finished mdrun",退出码 0,**不写 .gro**
#      SIGTERM 抢占 -> 日志有 "Finished mdrun",退出码 1,**不写 .gro**
#      真跑满 nsteps -> 日志有,**且写 .gro**
#    GROMACS 只在 step_rel == nsteps 时才写 confout.gro,提前结束一律不写。
#    本集群 PreemptMode=REQUEUE、KillWait=30s,而本体系收到 SIGTERM 只需约 1.6 秒
#    就能优雅收尾 —— 所以抢占几乎必然留下 "Finished mdrun"。只看日志会把一个
#    只跑了 8 ns 的窗口判为完成,而 WHAM 读 pullx.xvg 不看步数,会照单全收。
if [ -f umbrella.gro ] && grep -q "Finished mdrun" umbrella.log 2>/dev/null; then
  echo "  [skip] 窗口 ${WIN} 已完成"; exit 0
fi

if [ ! -f umbrella.tpr ]; then
  # 把该窗口的中心写进 mdp(pull-coord1-init),并关掉 start=yes
  sed -e 's/^pull-coord1-start.*/pull-coord1-start       = no/' "$WDIR/umbrella.mdp" > win.mdp
  echo "pull-coord1-init        = ${CENTER}" >> win.mdp
  gmx grompp -f win.mdp -o umbrella.tmp.tpr -c "$WDIR/win${WIN}.gro" \
             -p "$INDIR/topol.top" -n "$WDIR/pull_index.ndx" -maxwarn 1
  mv umbrella.tmp.tpr umbrella.tpr
fi

cpi=""
if   [ -f umbrella.cpt ];      then cpi="-cpi umbrella.cpt"
elif [ -f umbrella_prev.cpt ]; then cpi="-cpi umbrella_prev.cpt"; fi

# -cpt 2:默认 15 分钟落盘;在可抢占队列上,间隔太长会导致反复从零重跑。
# -maxh 35:比 --time 的 36h 略短,让 mdrun 优雅收尾而不是被 SIGKILL。
# MAXH 控制**本轮**跑多久(小时),默认 35 = 一口气跑满 50 ns。
# 分批模式:设成 3.5 让每轮只跑约 12 ns,这样 26 个窗口能快速各跑一轮、
# 尽早做收敛判断;不够再重提,-cpi 从 checkpoint 续上,不浪费任何采样。
# ⚠️ -maxh 触发时 GROMACS **不写 .gro**(实测),所以完成判据不会被误判为已完成 ——
#    这正是分批模式能成立的前提。
gmx mdrun -deffnm umbrella ${GPU} ${cpi} -cpt 2 -maxh ${MAXH:-35} \
          -px pullx.xvg -pf pullf.xvg

echo "=== [$(date)] ${SYS} 窗口 ${WIN} 完成 ==="
