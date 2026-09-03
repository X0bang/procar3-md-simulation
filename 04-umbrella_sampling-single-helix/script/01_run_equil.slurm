#!/bin/bash
#SBATCH --job-name=sh_equil
#SBATCH --account=wehi
# 默认不指定 QOS → 走非bonus(gpgpu,不可被抢占,每用户≤8卡)。
# 非bonus额度不够时再加 --qos=bonus(可被抢占,靠下面的断点续跑兜底)。
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=2-00:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=1-4
#SBATCH --output=log/equil_%A_%a.out
#SBATCH --error=log/equil_%A_%a.err
#
# 单helix插入 PMF —— Stage 01:min → CHARMM-GUI 六步平衡 → NPT relax(每体系一个 array 任务)。
# 改自 ../../umbrella_sampling/script/01_run_equil.slurm(平衡流程完全相同,只换路径与体系名)。
#
# 资源配置依据 —— 本体系(133,598 原子)在 A30 上的实测基准(script/bench_resources.slurm):
#     核数  plain   offload
#      2    41.2     70.3      <- offload 在低核数下 +71%
#      4    76.6     76.5      <- 拿到 92% 峰值速度
#      8    82.2     79.1
#     16    83.0     78.6      <- 只比 8 核快 1%,纯浪费
#   ⚠️ 上表的"核数"是 -ntomp 值 = **物理核**;而 --cpus-per-task 因 ThreadsPerCore=2
#      要除以 2。所以 --cpus-per-task=4 只有 2 个物理核,对应表里的 "2 核"那一行。
#   计费 CPU=1.0/核 Mem=2.0/**GiB** GPU=2.0/张(实测 scontrol + 分区总量逐位验证)。
#   4cpu/1G = 8 单位/小时。内存实测 MaxRSS 295-443 MB(含 13 小时长跑),1G 留 ~3 倍余量;
#   grompp 峰值仅 44 MB,从来不是瓶颈。2G->1G 直接省掉整个 campaign 约 20% 的账单。
#
# ⚠️ 关于 GPU offload 的两个纠正(2026-07-26 复核):
#   1. GROMACS **2023 起 -update 默认就是 gpu**,且 posres/dihres 与 GPU update 完全兼容
#      (源码 decideWhetherToUseGpuForUpdate 的阻断清单里没有 posres)。日志实测:带
#      -DPOSRES 的 step6.3 照样打印 "PP task will update and constrain coordinates on the GPU"。
#      所以不要再写 "-update cpu",那才是真的性能损失。
#   2. 真正需要显式开的是 **-bonded gpu**:-bonded auto 在 -pme gpu 时解析为 CPU。
#      本作业只分到 2 个物理核(--cpus-per-task=4,ThreadsPerCore=2),CPU 是瓶颈,
#      实测 bonded 搬到 GPU 后 41.2 -> 70.3 ns/day(+71%)。
#      (核多时反而不该开:CPU 算 bonded 与 GPU 重叠是免费的,搬走只会拉长 GPU 关键路径。)
#
# 断点续跑安全:被抢占重排后用同一 JobID 从头重跑本脚本;
#   已完成阶段(.gro 存在)直接跳过,进行中的阶段用 -cpi 从最近 checkpoint 续算。
#
# 提交:  sbatch 01_run_equil.slurm                 # 四体系
#         sbatch --array=4 01_run_equil.slurm       # 只跑 T4
#         sbatch --qos=bonus 01_run_equil.slurm     # 非bonus的8卡额度满了才这样
# A30 排满时:  sbatch --gres=gpu:A100:1 01_run_equil.slurm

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
RELAX_NS=30                                    # relax 时长(ns)

SYSTEMS=(_ T1 T2 T3 T4)
SYS=${SYSTEMS[$SLURM_ARRAY_TASK_ID]}
INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
WORK="$US_DIR/01_equilibration/$SYS"
mkdir -p "$WORK"; cd "$WORK"

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -bonded gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] ${SYS} on $(hostname); 输入=${INDIR}; 重启次数=${SLURM_RESTART_COUNT:-0} ==="

# 建库设置自检 —— 这两项错了,本体系与主体系不可比,后面全白跑
CFG=$(dirname "$INDIR")/input.config.dat
if [ -f "$CFG" ]; then
  grep -q '"hmr":false' "$CFG"                        || { echo "❌ ${SYS}: hmr 不是 false"; exit 1; }
  grep -q 'toppar_all36_lipid_cationpi_wyf' "$CFG"    || { echo "❌ ${SYS}: 缺 WYF cation-π 参数"; exit 1; }
  echo "  ✓ 建库自检通过(hmr:false + WYF)"
fi
grep -q '^pcoupltype *= *semiisotropic' "$INDIR/step7_production.mdp" || { echo "❌ ${SYS}: 不是 semiisotropic"; exit 1; }

# 断点续跑安全的 mdrun:.gro 已存在=已完成→跳过;否则 grompp(缺 tpr 才做)+ mdrun(有 cpt 就 -cpi 续)
run_md () {
  local deffnm=$1 mdp=$2 conf=$3 refc=${4:-} extra=${5:-$GPU}
  # ⚠️ 完成判据必须是 **.gro 存在**(可选再加日志确认),**绝不能只看 "Finished mdrun"。**
  #    集群实测(GROMACS 2024.2):
  #      -maxh 触发   -> 日志有 "Finished mdrun",退出码 0,**不写 .gro**
  #      SIGTERM 抢占 -> 日志有 "Finished mdrun",退出码 1,**不写 .gro**
  #      真跑满 nsteps -> 日志有,**且写 .gro**
  #    GROMACS 只在 step_rel == nsteps 时才写 confout.gro,提前结束一律不写。
  #    本集群 PreemptMode=REQUEUE、KillWait=30s,而本体系收到 SIGTERM 只需约 1.6 秒
  #    就能优雅收尾 —— 所以抢占几乎必然留下 "Finished mdrun"。只看日志会把一个
  #    只跑了 8 ns 的窗口判为完成,而 WHAM 读 pullx.xvg 不看步数,会照单全收。
  if [ -f "${deffnm}.gro" ] && grep -q "Finished mdrun" "${deffnm}.log" 2>/dev/null; then
    echo "  [skip] ${deffnm} 已完成"; return 0
  fi
  if [ ! -f "${deffnm}.tpr" ]; then
    # 写到临时名再 mv:grompp 被 SIGKILL 会留下截断的 .tpr,之后每次重启都会复用它并失败
    if [ -n "$refc" ]; then
      gmx grompp -f "$mdp" -o "${deffnm}.tmp.tpr" -c "$conf" -r "$refc" -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
    else
      gmx grompp -f "$mdp" -o "${deffnm}.tmp.tpr" -c "$conf" -p "$INDIR/topol.top" -n "$INDIR/index.ndx"
    fi
    mv "${deffnm}.tmp.tpr" "${deffnm}.tpr"
  fi
  local cpi=""
  if   [ -f "${deffnm}.cpt" ];      then cpi="-cpi ${deffnm}.cpt"
  elif [ -f "${deffnm}_prev.cpt" ]; then cpi="-cpi ${deffnm}_prev.cpt"; fi
  # -cpt 2: 默认 15 分钟落盘一次,而单个平衡阶段只要 4-11 分钟 —— 被抢占时几乎必然
  #         还没有 checkpoint,只能从零重跑。在可抢占队列上这可能永远跑不完。
  # -maxh : 撞到 --time 墙时优雅收尾,而不是被 SIGKILL。
  gmx mdrun -deffnm "${deffnm}" ${extra} ${cpi} -cpt 2 -maxh 47
}

# 最小化(纯 CPU 线程,不上 GPU offload)
run_md step6.0_minimization "$INDIR/step6.0_minimization.mdp" \
       "$INDIR/step5_input.gro" "$INDIR/step5_input.gro" "-ntomp ${NT} -ntmpi 1"

# 六步平衡(-r 始终指向 step5_input)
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
DEST="$US_DIR/01_equilibration/ref/$SYS"; mkdir -p "$DEST"
cp -f step6.6_equilibration.gro "$DEST/" 2>/dev/null || true
cp -f step7_relax.gro "$DEST/step7_relax_final.gro" 2>/dev/null || true
cp -f step7_relax.tpr "$DEST/" 2>/dev/null || true

echo "=== [$(date)] ${SYS} 平衡完成 -> $DEST ==="
echo "    下一步 SMD 之前请人工核验:盒子 XY 是否收敛(预期从 101.1 Å 收缩到 ~98 Å)、"
echo "    螺旋倾角(单链无三聚体支撑,预期比 trimer 的 22-24° 更大)、KRG 是否仍在下叶。"
