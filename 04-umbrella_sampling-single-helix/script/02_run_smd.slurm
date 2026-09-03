#!/bin/bash
#SBATCH --job-name=sh_smd
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=1-4
#SBATCH --output=log/smd_%A_%a.out
#SBATCH --error=log/smd_%A_%a.err
#
# Stage 02:沿膜法向的 steered MD,把螺旋核心从膜心拉到界面,为开窗生成路径。
#
# 反应坐标(plan.md §3.3,2026-07-26 定案):
#   pull-coord1-geometry = distance,dim = N N Y(只取 z)
#   group1 = LOWP      下叶磷平面(`a P & r POPE POPS`,上叶纯 POPC 所以这句精确选出下叶)
#   group2 = HELIXCORE 螺旋核心(去两端各 6 个残基)
#
# ⚠️ 为什么参考组不是"整张双层"(这是踩过的坑,别改回去):
#   螺旋核心 COM 本就在膜心,以双层为参考时起始距离仅 0.066 nm。而 `distance` 几何算的是
#   **无符号**的 |z₂−z₁| —— 热涨落穿过零点时坐标会反弹而非变负,且近零窗口会把 ±z 折叠在一起,
#   PMF 直接错。改用有符号的 `direction` 几何又会被 grompp 拒绝:该几何检查完整三维跨度,
#   而膜在 xy 铺满整盒(盒心到角落 7.15 nm > 半盒 5.06 nm),指定 pbcatom 也救不了。
#   下叶磷平面把零点推到 1.88 nm 处,全程不近零,同时它在 z 上只有 0.46 nm 厚,不踩 PBC。
#   读 PMF 时减去膜半厚 2.015 nm 即可换算回"相对膜心"。
#
# 资源:4核/1G/offload —— 依据见 01_run_equil.slurm 头部的基准数据。
#   -update gpu 是 GROMACS 2023+ 的默认(与 posres 也兼容);真正需要显式开的是 -bonded gpu:
#   本作业只有 2 个物理核(--cpus-per-task=4, ThreadsPerCore=2),CPU 是瓶颈,实测 +71%。
#
# 提交: bash script/submit.sh script/02_run_smd.slurm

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
PULL_NM=2.5          # 目标位移(nm);窗口只用到 0→2.5,这里多拉 0.5 留余量
RATE=0.0005          # nm/ps
EXTRA_NM=0.5

SYSTEMS=(_ T1 T2 T3 T4)
SYS=${SYSTEMS[$SLURM_ARRAY_TASK_ID]}
# 每体系的螺旋核心残基范围(总残基数 - 两端各 6)
declare -A CORE=( [T1]="7-23" [T2]="7-24" [T3]="7-24" [T4]="7-25" )
CR=${CORE[$SYS]}

INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
REF="$US_DIR/01_equilibration/ref/$SYS"
WORK="$US_DIR/02_smd/$SYS"; mkdir -p "$WORK"; cd "$WORK"

[ -f "$REF/step7_relax_final.gro" ] || { echo "❌ ${SYS}: 平衡结果不存在,先跑 01_run_equil"; exit 1; }

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] SMD ${SYS} on $(hostname); 核心残基 ${CR}; 重启=${SLURM_RESTART_COUNT:-0} ==="

# ---------- 1) 起始结构去 PBC(蛋白整体化并居中)----------
if [ ! -f smd_start.gro ]; then
  # 写临时名再 mv:被抢占时不会留下截断文件被后续复用
  printf "SOLU\nSystem\n" | gmx trjconv -s "$REF/step7_relax.tpr" -f "$REF/step7_relax_final.gro" \
      -n "$INDIR/index.ndx" -pbc mol -center -o smd_start.tmp.gro >/dev/null
  mv smd_start.tmp.gro smd_start.gro
fi

# ---------- 2) index:HELIXCORE + LOWP ----------
if [ ! -f pull_index.ndx ]; then
  printf '"SOLU" & r %s\nname 5 HELIXCORE\na P & r POPE POPS\nname 6 LOWP\nq\n' "$CR" \
    | gmx make_ndx -f smd_start.gro -n "$INDIR/index.ndx" -o pull_index.tmp.ndx >/dev/null
  mv pull_index.tmp.ndx pull_index.ndx
  nc=$(awk '/\[ HELIXCORE \]/{f=1;next} f&&/^\[/{exit} f{n+=NF} END{print n}' pull_index.ndx)
  nl=$(awk '/\[ LOWP \]/{f=1;next} f&&/^\[/{exit} f{n+=NF} END{print n}' pull_index.ndx)
  echo "  HELIXCORE ${nc} 原子, LOWP ${nl} 原子(应为 170 = 119 POPE + 51 POPS)"
  [ "$nl" -eq 170 ] || { echo "❌ LOWP 原子数不对(得到 $nl,应 170),检查脂质组成"; exit 1; }
  [ "$nc" -gt 150 ] || { echo "❌ HELIXCORE 只有 $nc 个原子,残基范围 ${CR} 可能不对"; exit 1; }
fi

# ---------- 3) SMD mdp ----------
TOTAL_NM=$(python3 -c "print($PULL_NM+$EXTRA_NM)")
NSTEPS=$(python3 -c "print(int($TOTAL_NM/$RATE/0.002))")     # 位移/速率 = ps,再 /dt
if [ ! -f smd.mdp ]; then
  sed -e "s/^nsteps.*/nsteps                  = ${NSTEPS}    ;; ${TOTAL_NM} nm @ ${RATE} nm\/ps/" \
      -e 's/^nstxout-compressed.*/nstxout-compressed      = 2500       ;; 5 ps\/frame,开窗要够密/' \
      "$INDIR/step7_production.mdp" > smd.mdp
  cat >> smd.mdp <<EOF

; ---- Pull code:沿膜法向把螺旋核心拉出膜 ----
pull                    = yes
pull-ngroups            = 2
pull-ncoords            = 1
pull-group1-name        = LOWP        ; 下叶磷平面(见脚本头部为何不用整张双层)
pull-group2-name        = HELIXCORE
pull-coord1-type        = umbrella
pull-coord1-geometry    = distance
pull-coord1-groups      = 1 2
pull-coord1-dim         = N N Y       ; 只取 z;这也让 GROMACS 只检查 z 跨度
pull-coord1-start       = yes
pull-coord1-rate        = ${RATE}
pull-coord1-k           = 1000
pull-nstxout            = 500
pull-nstfout            = 500
EOF
fi

# ---------- 4) grompp + mdrun(断点续跑安全)----------
# ⚠️ 完成判据必须是 **.gro 存在**(可选再加日志确认),**绝不能只看 "Finished mdrun"。**
#    集群实测(GROMACS 2024.2):
#      -maxh 触发   -> 日志有 "Finished mdrun",退出码 0,**不写 .gro**
#      SIGTERM 抢占 -> 日志有 "Finished mdrun",退出码 1,**不写 .gro**
#      真跑满 nsteps -> 日志有,**且写 .gro**
#    GROMACS 只在 step_rel == nsteps 时才写 confout.gro,提前结束一律不写。
#    本集群 PreemptMode=REQUEUE、KillWait=30s,而本体系收到 SIGTERM 只需约 1.6 秒
#    就能优雅收尾 —— 所以抢占几乎必然留下 "Finished mdrun"。只看日志会把一个
#    只跑了 8 ns 的窗口判为完成,而 WHAM 读 pullx.xvg 不看步数,会照单全收。
if ! { [ -f smd.gro ] && grep -q "Finished mdrun" smd.log 2>/dev/null; }; then
  if [ ! -f smd.tpr ]; then
    gmx grompp -f smd.mdp -o smd.tmp.tpr -c smd_start.gro \
               -p "$INDIR/topol.top" -n pull_index.ndx 2>&1 | tee grompp.log
    [ -f smd.tmp.tpr ] || { echo "❌ grompp 失败,见 grompp.log"; exit 1; }
    mv smd.tmp.tpr smd.tpr
    # ⚠️ 整个 5200 ns 都建立在"起始反应坐标 ≈ 膜半厚"这一个数上,必须核验。
    #    四体系建库时是 1.85-1.92 nm;平衡后应仍在此附近(T2 实测 1.946,
    #    与其平衡后 P–P/2 = 2.035 nm 相符,说明螺旋核心确实居于膜心)。
    #    若 §3.2 预警的"T2 站不住 TM、自漂界面"真发生了,这个数会明显偏离 ——
    #    那不是 bug 而是"插入弱"的物理信号,但必须停下来人工判断。
    D0=$(grep -A3 "Pull group  natoms" grompp.log | awk '$1==2{print $4}' | head -1)
    if [ -z "$D0" ]; then
      echo "⚠ 未能从 grompp.log 解析起始坐标 —— 跳过断言,请人工核对 pullx.xvg 首行"
    else
      echo "  起始反应坐标 = ${D0} nm(膜半厚约 2.0,预期区间 1.70-2.10)"
      awk -v d="$D0" 'BEGIN{exit !(d+0>1.70 && d+0<2.10)}' \
        || { echo "❌ 起始坐标 ${D0} nm 超出预期 —— 螺旋可能已漂离膜心,停下人工确认"; exit 1; }
    fi
  fi
  cpi=""
  if   [ -f smd.cpt ];      then cpi="-cpi smd.cpt"
  elif [ -f smd_prev.cpt ]; then cpi="-cpi smd_prev.cpt"; fi
  gmx mdrun -deffnm smd ${GPU} -px pullx.xvg -pf pullf.xvg ${cpi} -cpt 2 -maxh 7.5
fi

echo "=== [$(date)] SMD ${SYS} 完成 ==="
awk '!/^[#@]/{if(NR<20)a=$2; b=$2} END{printf "    反应坐标 %.3f -> %.3f nm(减 2.015 即相对膜心)\n", a, b}' pullx.xvg
echo "    下一步:看 pullx.xvg 跨度与 pullf.xvg 力曲线,再定窗口。"
