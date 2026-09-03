#!/bin/bash
#SBATCH --job-name=us_smd
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=1-4
#SBATCH --output=log/smd_%A_%a.out
#SBATCH --error=log/smd_%A_%a.err
# NOTE: -o/-e are relative to the submission directory (SLURM cannot expand
# PROJECT_ROOT before parsing #SBATCH directives) — submit this script from
# inside 02-umbrella_sampling/, e.g. `sbatch script/02_run_smd.slurm`.
#
# 伞形采样 Stage 02:steered MD,把 chA 沿"膜平面内 chA<->BC 质心距离"从平衡值拉到 ~+4 nm。
#
# 反应坐标: pull geometry=distance, dim=Y Y N(膜面内 xy,排除法向 z)
#           group1=BCc(参考), group2=chAc(被拉), rate=0.0005 nm/ps, k=1000
# ⚠️ pull 组用"螺旋核心":每链去掉两端各 TRIM_RES=6 个残基。原因:整条 ~4.5nm TM 螺旋
#    接近半个 Z 盒子(~4.3nm),超过 GROMACS 对 pull 组 COM-PBC 的"不得大于半盒"限制;
#    去掉柔性 junction 末端后核心 ~17-19 残基,安全通过,且核心COM≈全链COM(坐标基本不变)。
#    起始结构先 -pbc mol -center 去PBC(大组必需)。
#
# 默认非bonus(≤8卡);先只跑 T1 试:  sbatch --array=1 02_run_smd.slurm
# 四个一起: sbatch 02_run_smd.slurm    非bonus满转bonus: sbatch --qos=bonus 02_run_smd.slurm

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
TRIM_RES=6                                          # 每链两端各去掉的残基数

SYSTEMS=(_ T1 T2 T3 T4)
SYS=${SYSTEMS[$SLURM_ARRAY_TASK_ID]}
declare -A NAT=( [T1]=456 [T2]=474 [T3]=525 [T4]=548 )     # 每链蛋白原子数
declare -A NRES=( [T1]=29 [T2]=30 [T3]=30 [T4]=31 )        # 每链残基数
NA=${NAT[$SYS]}; NR=${NRES[$SYS]}; TRIM=$(( TRIM_RES*NA/NR ))

INDIR=$(ls -d "$HOME_US"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
REF="$HOME_US/01_equilibration/ref/$SYS"
WORK="$SCRATCH_US/02_smd/$SYS"; mkdir -p "$WORK"; cd "$WORK"

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -ntomp ${NT} -ntmpi 1"
echo "=== [$(date)] SMD ${SYS} on $(hostname); 每链 ${NA} 原子/${NR} 残基; trim ${TRIM}原子/端; 重启=${SLURM_RESTART_COUNT:-0} ==="

# ---------- 1) 起始结构去PBC(蛋白整体化居中,大 pull 组必需)----------
if [ ! -f smd_start.gro ]; then
  printf "SOLU\nSystem\n" | gmx trjconv -s "$REF/step7_relax.tpr" -f "$REF/step7_relax_final.gro" \
      -n "$INDIR/index.ndx" -pbc mol -center -o smd_start.gro >/dev/null 2>&1
fi

# ---------- 2) 螺旋核心 pull 组 chAc/chBc/chCc + 合并 BCc(去两端各 TRIM 原子)----------
if [ ! -f chain_index.ndx ]; then
  a1=$((1+TRIM));      a2=$((NA-TRIM))
  b1=$((NA+1+TRIM));   b2=$((2*NA-TRIM))
  c1=$((2*NA+1+TRIM)); c2=$((3*NA-TRIM))
  printf "a %d-%d\nname 5 chAc\na %d-%d\nname 6 chBc\na %d-%d\nname 7 chCc\n6 | 7\nname 8 BCc\nq\n" \
      "$a1" "$a2" "$b1" "$b2" "$c1" "$c2" \
    | gmx make_ndx -f "$REF/step7_relax.tpr" -n "$INDIR/index.ndx" -o chain_index.ndx >/dev/null 2>&1
  echo "  chain_index.ndx: chAc/chBc/chCc(核心 $((NA-2*TRIM)) 原子/链), BCc=chBc|chCc"
fi

# ---------- 3) SMD pull mdp(由 production mdp 派生)----------
if [ ! -f smd.mdp ]; then
  sed -e 's/^nsteps.*/nsteps                  = 4000000    ;; 8 ns SMD/' \
      -e 's/^nstxout-compressed.*/nstxout-compressed      = 5000       ;; 10 ps\/frame/' \
      "$INDIR/step7_production.mdp" > smd.mdp
  cat >> smd.mdp <<'EOF'

; ---- Pull code: SMD 把 chA 核心沿膜面内拉离 BC 核心 ----
pull                    = yes
pull-ngroups            = 2
pull-ncoords            = 1
pull-group1-name        = BCc
pull-group2-name        = chAc
pull-coord1-type        = umbrella
pull-coord1-geometry    = distance
pull-coord1-groups      = 1 2
pull-coord1-dim         = Y Y N        ; 只算 xy(膜面内),排除法向 z
pull-coord1-start       = yes
pull-coord1-rate        = 0.0005       ; nm/ps -> 8 ns 拉 ~4 nm
pull-coord1-k           = 1000         ; kJ/mol/nm^2
pull-nstxout            = 500
pull-nstfout            = 500
EOF
fi

# ---------- 4) grompp + mdrun(requeue 安全)----------
if [ ! -f smd.gro ]; then
  [ -f smd.tpr ] || gmx grompp -f smd.mdp -o smd.tpr -c smd_start.gro -p "$INDIR/topol.top" -n chain_index.ndx
  cpi=""; [ -f smd.cpt ] && cpi="-cpi smd.cpt"
  gmx mdrun -deffnm smd ${GPU} -px pullx.xvg -pf pullf.xvg ${cpi}
fi

echo "=== [$(date)] SMD ${SYS} 完成。路径: smd.xtc; 反应坐标: pullx.xvg。看跨度定开窗。 ==="
