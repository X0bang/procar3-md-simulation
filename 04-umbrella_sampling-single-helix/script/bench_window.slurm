#!/bin/bash
#SBATCH --job-name=sh_bw
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --qos=bonus
#SBATCH --mem=1G
#SBATCH --time=00:40:00
#SBATCH --output=log/benchw_%j.out
#SBATCH --error=log/benchw_%j.err
#
# 窗口阶段的资源基准 —— 重做版。修掉了第一版 bench_resources.slurm 的三个方法学缺陷:
#
#   ❌ 旧版用 `-ntomp N` 在一次 16 核分配里模拟"只申请 N 核"。
#      集群 ThreadsPerCore=2,--cpus-per-task=N 只给 N/2 个物理核,而 -ntomp 是物理核 ——
#      两者差一倍,导致"16 核只比 8 核快 1%"这种伪结论(其实两行是同样 8 个物理核)。
#   ✅ 新版:核数由 **--cpus-per-task 真实分配**决定,每个核数配置单独提一个作业。
#
#   ❌ 旧版用 step5_input.gro(未平衡):无速度需从 T=0 加热;rlist 被自动调到 1.404
#      而真实作业是 1.28(邻居对多 1.32 倍);盒子还没收缩,密度偏低 6%。
#   ✅ 新版:用 step6.6_equilibration.gro,并带 **pull code**(窗口阶段真实负载 ——
#      umbrella pull 会让 GPU-resident 模式每步做一次阻塞的坐标 D2H + 力 H2D)。
#
#   ❌ 旧版单次测量,而同型号卡的跨作业波动接近 2 倍,根本区分不出 76.6 与 76.5;
#      且配置按核数单调顺序跑,节点负载漂移会完美混叠到核数轴上。
#   ✅ 新版:每配置 3 次重复、**打乱顺序**、报 mean±sd;并加 -resethway 排除启动开销。
#
# 用法(核数由提交参数决定,每个核数一个作业):
#   for c in 2 4 8; do sbatch --cpus-per-task=$c --gres=gpu:A30:1 script/bench_window.slurm; done
#   for c in 4 8;   do sbatch --cpus-per-task=$c --gres=gpu:A100:1 script/bench_window.slurm; done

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
SYS=T1
NSTEPS=30000            # 60 ps;配合 -resethway,后 30 ps 计时
REPEATS=3

INDIR=$(ls -d "$US_DIR"/00_charmm_gui/${SYS}-charmm-gui-*/gromacs)
EQ="$US_DIR/01_equilibration/$SYS/step6.6_equilibration.gro"
NT="${SLURM_CPUS_PER_TASK}"
WORK="$US_DIR/bench_window/c${NT}_$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1 | tr -d ' ' | tr -dc 'A-Za-z0-9')"
mkdir -p "$WORK"; cd "$WORK"

[ -f "$EQ" ] || { echo "❌ 平衡结构还没有:$EQ"; exit 1; }
module load gromacs/2024.2_CUDA12.4

CARD=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)
PHYS=$(( NT / 2 ))      # ThreadsPerCore=2
echo "=== [$(date)] 窗口基准 on $(hostname) / ${CARD} ==="
echo "    --cpus-per-task=${NT}  => 约 ${PHYS} 个物理核"
grep -m1 "total.*cores.*processing units" /dev/null 2>/dev/null || true

# ---- 带 pull code 的窗口 mdp(与真实窗口一致)----
if [ ! -f bench.tpr ]; then
  printf '"SOLU" & r 7-23\nname 5 HELIXCORE\na P & r POPE POPS\nname 6 LOWP\nq\n' \
    | gmx make_ndx -f "$EQ" -n "$INDIR/index.ndx" -o bw.ndx >/dev/null 2>&1
  sed -e "s/^nsteps.*/nsteps = ${NSTEPS}/" \
      -e 's/^nstxout-compressed.*/nstxout-compressed = 500000/' "$INDIR/step7_production.mdp" > bench.mdp
  cat >> bench.mdp <<'EOF'
pull                    = yes
pull-ngroups            = 2
pull-ncoords            = 1
pull-group1-name        = LOWP
pull-group2-name        = HELIXCORE
pull-coord1-type        = umbrella
pull-coord1-geometry    = distance
pull-coord1-groups      = 1 2
pull-coord1-dim         = N N Y
pull-coord1-start       = yes
pull-coord1-rate        = 0.0
pull-coord1-k           = 1000
pull-nstxout            = 500
pull-nstfout            = 500
EOF
  gmx grompp -f bench.mdp -o bench.tpr -c "$EQ" -p "$INDIR/topol.top" -n bw.ndx -maxwarn 2 >/dev/null 2>&1
fi

# ---- 打乱顺序跑重复 ----
RESULT=$WORK/res.txt; : > "$RESULT"
ORDER=$(python3 -c "
import itertools
runs=[(m,r) for m in ('default','bondedgpu') for r in range(1,$REPEATS+1)]
# 固定但非单调的顺序:交错模式,避免节点负载漂移混叠到配置轴上
runs.sort(key=lambda t:(t[1], t[0]))
print(' '.join(f'{m}:{r}' for m,r in runs))")
echo "    执行顺序: $ORDER"
printf "\n%-11s %-4s %10s\n" "模式" "重复" "ns/day"
printf -- "-----------------------------------\n"
for item in $ORDER; do
  MODE=${item%%:*}; REP=${item##*:}
  case $MODE in
    default)   OPT="-nb gpu -pme gpu" ;;                    # -bonded auto -> CPU;-update 默认已是 gpu
    bondedgpu) OPT="-nb gpu -pme gpu -bonded gpu" ;;
  esac
  tag="${MODE}_r${REP}"; rm -f ${tag}.* 2>/dev/null || true
  if gmx mdrun -s bench.tpr -deffnm "$tag" ${OPT} -ntomp $NT -ntmpi 1 \
       -resethway -nsteps ${NSTEPS} >/dev/null 2>&1; then
    ns=$(awk '/Performance:/{print $2}' ${tag}.log | tail -1)
    printf "%-11s %-4s %10s\n" "$MODE" "$REP" "${ns:-?}"
    echo "$MODE $ns" >> "$RESULT"
  else
    printf "%-11s %-4s %10s\n" "$MODE" "$REP" "失败"
  fi
  rm -f ${tag}.xtc ${tag}.trr ${tag}.edr ${tag}.cpt ${tag}_prev.cpt 2>/dev/null || true
done

echo
python3 - "$RESULT" "$NT" "$CARD" <<'PY'
import sys, statistics as st
rows=[l.split() for l in open(sys.argv[1]) if len(l.split())==2]
NT=int(sys.argv[2]); card=sys.argv[3]
by={}
for m,v in rows: by.setdefault(m,[]).append(float(v))
cost_hr = NT*1.0 + 1*2.0 + 1*2.0          # cpu + mem(1GiB x2) + gpu
print(f"{'模式':<11}{'n':>3}{'均值':>9}{'标准差':>9}{'单位/ns':>10}")
print("-"*44)
for m,v in sorted(by.items()):
    mu=st.mean(v); sd=st.stdev(v) if len(v)>1 else 0.0
    print(f"{m:<11}{len(v):>3}{mu:>9.1f}{sd:>9.1f}{cost_hr*24/mu:>10.2f}")
print(f"\n配置: --cpus-per-task={NT} (~{NT//2} 物理核), --mem=1G, {card}")
print(f"计费 {cost_hr:.0f} 单位/小时")
PY
echo "=== [$(date)] 完成 ==="
