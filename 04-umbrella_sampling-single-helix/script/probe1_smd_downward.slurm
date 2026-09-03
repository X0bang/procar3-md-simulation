#!/bin/bash
#SBATCH --job-name=p1_dn
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --array=1-8
#SBATCH --output=log/probe1_%A_%a.out
#SBATCH --error=log/probe1_%A_%a.err
#
# 探测 1(2026-07-27):**往 −z 拉** —— 检验"拉出方向选错"吃掉了多少代价。
#
# 为什么做这个(plan.md 顶部 2026-07-27 修订节 / 05_analysis/FINDING_*.md):
#   KRG(Lys-Arg-Gly)锚在**下叶**。原方案往 +z 拉(穿上叶 POPC 出膜)= 强行把 Lys+Arg
#   拖过整个疏水核 —— 实测后果:疏水核内水分子 2 → 79-92(一条贯穿水孔),KR 电荷被拖到
#   双层正中面,PMF 里几乎全是膜缺陷形成能。往 −z 拉则 KRG **一次都不过核**。
#   plan.md §3.4 声称 +z 是"被几何强制的",但那个几何约束来自参考组的选择,不是物理。
#
# ⚠️ 关键:**不能简单把 rate 取反。**
#   原参考组是 LOWP(下叶磷平面),坐标 = |z_helix − z_LOWP| ≈ 1.9 nm。往下拉会让它先减到 0
#   再增大 —— 正好踩中 `distance` 几何的**过零折叠**(原脚本头部警告过的坑:无符号距离在
#   零点附近会把 ±z 折叠在一起)。
#   正解:参考组换成 **UPP(上叶磷平面,`a P & r POPC`)**。螺旋在膜心时距上叶 P 面同样约
#   2.0 nm,往下走时该距离**单调增大**,全程不近零。rate 保持 **正号**。
#
# 对比基准(现有 +z SMD 的峰值力,完全相同的速率与位移):
#   T1 483 / T2 435 / T3 445 / T4 435 kJ/mol/nm
# 本探测刻意使用**完全相同**的 RATE 与 TOTAL_NM,否则峰值力不可比。
#
# 每体系 2 个独立复制(不同 gen-vel 种子)以估计噪声。共 8 个作业 × 6 ns ≈ 12 GPU-小时。
#
# 提交: bash script/submit.sh script/probe1_smd_downward.slurm

set -euo pipefail
_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    [ -f "$dir/.procar3-root" ] && { echo "$dir"; return 0; }
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2; return 1
}
# sbatch 把脚本复制到 /var/spool/slurmd/jobN/slurm_script,BASH_SOURCE 找不到 .procar3-root
if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then SCRIPT_DIR="$SLURM_SUBMIT_DIR"
else SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; fi
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
US_DIR="$PROJECT_ROOT/04-umbrella_sampling-single-helix"

RATE=0.0005          # nm/ps —— 必须与 +z SMD 相同,否则峰值力不可比
TOTAL_NM=3.0         # 同上

# array 1-8 -> 体系 × 复制
IDX=$((SLURM_ARRAY_TASK_ID - 1))
SYSTEMS=(T1 T2 T3 T4)
SYS=${SYSTEMS[$((IDX % 4))]}
REP=$((IDX / 4 + 1))
declare -A CORE=( [T1]="7-23" [T2]="7-24" [T3]="7-24" [T4]="7-25" )
CR=${CORE[$SYS]}

INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
REF="$US_DIR/01_equilibration/ref/$SYS"
SRC="$US_DIR/02_smd/$SYS"                       # 复用已去 PBC 的起始结构
WORK="$US_DIR/06_probe1_downward/${SYS}_rep${REP}"; mkdir -p "$WORK"; cd "$WORK"

[ -f "$REF/step7_relax_final.gro" ] || { echo "❌ ${SYS}: 平衡结果不存在"; exit 1; }

module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK}"
GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntomp ${NT} -ntmpi 1"

echo "=== [$(date)] 探测1 −z ${SYS} rep${REP} on $(hostname); 核心 ${CR}; 重启=${SLURM_RESTART_COUNT:-0} ==="

# ---------- 1) 起始结构(与 +z SMD 用同一个,保证唯一变量是方向)----------
if [ ! -f start.gro ]; then
  if [ -f "$SRC/smd_start.gro" ]; then
    cp "$SRC/smd_start.gro" start.tmp.gro
  else
    printf "SOLU\nSystem\n" | gmx trjconv -s "$REF/step7_relax.tpr" -f "$REF/step7_relax_final.gro" \
        -n "$INDIR/index.ndx" -pbc mol -center -o start.tmp.gro >/dev/null
  fi
  mv start.tmp.gro start.gro
fi

# ---------- 2) index:HELIXCORE + UPP(上叶磷平面)----------
if [ ! -f pull_index.ndx ]; then
  printf '"SOLU" & r %s\nname 5 HELIXCORE\na P & r POPC\nname 6 UPP\nq\n' "$CR" \
    | gmx make_ndx -f start.gro -n "$INDIR/index.ndx" -o pull_index.tmp.ndx >/dev/null
  mv pull_index.tmp.ndx pull_index.ndx
  nc=$(awk '/\[ HELIXCORE \]/{f=1;next} f&&/^\[/{exit} f{n+=NF} END{print n}' pull_index.ndx)
  nu=$(awk '/\[ UPP \]/{f=1;next} f&&/^\[/{exit} f{n+=NF} END{print n}' pull_index.ndx)
  echo "  HELIXCORE ${nc} 原子, UPP ${nu} 原子(应为 147 = 上叶 POPC)"
  [ "$nu" -eq 147 ] || { echo "❌ UPP 原子数不对(得到 $nu,应 147)"; exit 1; }
  [ "$nc" -gt 150 ] || { echo "❌ HELIXCORE 只有 $nc 个原子,残基范围 ${CR} 可能不对"; exit 1; }
fi

# ---------- 3) mdp ----------
NSTEPS=$(python3 -c "print(int($TOTAL_NM/$RATE/0.002))")
if [ ! -f dn.mdp ]; then
  sed -e "s/^nsteps.*/nsteps                  = ${NSTEPS}    ;; ${TOTAL_NM} nm @ ${RATE} nm\/ps/" \
      -e 's/^nstxout-compressed.*/nstxout-compressed      = 2500       ;; 5 ps\/frame/' \
      -e 's/^continuation.*/continuation            = no/' \
      "$INDIR/step7_production.mdp" > dn.mdp
  cat >> dn.mdp <<EOF

; ---- 探测1:往 −z 拉(KRG 先出膜)----
; 参考组是**上叶**磷平面 —— 螺旋往下走时距离单调增大,不踩 distance 几何的过零折叠。
pull                    = yes
pull-ngroups            = 2
pull-ncoords            = 1
pull-group1-name        = UPP         ; 上叶磷平面(a P & r POPC,147 原子)
pull-group2-name        = HELIXCORE
pull-coord1-type        = umbrella
pull-coord1-geometry    = distance
pull-coord1-groups      = 1 2
pull-coord1-dim         = N N Y
pull-coord1-start       = yes
pull-coord1-rate        = ${RATE}
pull-coord1-k           = 1000
pull-nstxout            = 500
pull-nstfout            = 500

; 每个复制独立生成速度
gen-vel                 = yes
gen-temp                = 310.15
gen-seed                = ${REP}7531
EOF
fi

# ---------- 4) grompp + mdrun ----------
# ⚠️ 完成判据必须是 .gro 存在。-maxh 与 SIGTERM 都会打印 "Finished mdrun" 但**不写 .gro**(实测)。
if ! { [ -f dn.gro ] && grep -q "Finished mdrun" dn.log 2>/dev/null; }; then
  if [ ! -f dn.tpr ]; then
    gmx grompp -f dn.mdp -o dn.tmp.tpr -c start.gro \
               -p "$INDIR/topol.top" -n pull_index.ndx 2>&1 | tee grompp.log
    [ -f dn.tmp.tpr ] || { echo "❌ grompp 失败,见 grompp.log"; exit 1; }
    mv dn.tmp.tpr dn.tpr
    # 起始坐标断言:螺旋核心居于膜心 ⇒ 距上叶磷平面应约等于膜半厚(~2.0 nm)。
    # 若明显偏离,说明螺旋不在膜心,整个对比失去基准。
    D0=$(grep -A3 "Pull group  natoms" grompp.log | awk '$1==2{print $4}' | head -1)
    if [ -n "$D0" ]; then
      # 上界 2.30 太紧,实测把 T4 挡掉了。四体系的螺旋核心都略低于膜心,而且偏移随
      # 构建体长度单调增大(实测 T1 −0.085 / T2 −0.109 / T3 −0.201 / T4 −0.308 nm),
      # 所以到上叶 P 面的距离是 膜半厚(2.02-2.05) + 该偏移 = 2.11 / 2.14 / 2.26 / 2.33。
      # T4 的 2.331 是正常几何,不是漂移。放宽到 2.50。
      echo "  起始反应坐标(距上叶P面) = ${D0} nm,预期 1.70-2.50"
      awk -v d="$D0" 'BEGIN{exit !(d+0>1.70 && d+0<2.50)}' \
        || { echo "❌ 起始坐标 ${D0} nm 超出预期,停下人工确认"; exit 1; }
    else
      echo "⚠ 未能解析起始坐标,请人工核对 pullx.xvg 首行"
    fi
  fi
  cpi=""
  if   [ -f dn.cpt ];      then cpi="-cpi dn.cpt"
  elif [ -f dn_prev.cpt ]; then cpi="-cpi dn_prev.cpt"; fi
  gmx mdrun -deffnm dn ${GPU} -px pullx.xvg -pf pullf.xvg ${cpi} -cpt 2 -maxh 7.5
fi

echo "=== [$(date)] 探测1 −z ${SYS} rep${REP} 完成 ==="
awk '!/^[#@]/ && NF>=2 {if($2>m)m=$2} END{printf "    −z 峰值力 %.0f kJ/mol/nm\n", m}' pullf.xvg
echo "    +z 基准: T1 483 / T2 435 / T3 445 / T4 435"
