#!/bin/bash
#SBATCH --job-name=sh_bench
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --qos=bonus
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=log/bench_%j.out
#SBATCH --error=log/bench_%j.err
#
# 资源基准测试 —— 定出 CPU 核数与 GPU offload 的最优组合。
#
# 设计要点:**所有配置在同一张卡、同一个节点上顺序跑完**。
#   不同节点/不同卡之间的差异足以淹没我们要测的效应,所以绝不能并行分开跑。
#   申请 16 核,再用 -ntomp 限制实际使用数 —— 这样一次分配就能扫完所有核数。
#
# 计费(实测 scontrol,PriorityFlags 为空 => SUM):
#   gpuq: CPU=1.0/核  Mem=2.0/GB  GPU=2.0/张
#   注意 Mem 是**每 GB 2.0**,不是"每 2GB 1.0" —— 内存是最贵的一项。
#
# 提交: sbatch script/bench_resources.slurm
#       sbatch --gres=gpu:A100:1 script/bench_resources.slurm    # 换卡型对比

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
WORK="$US_DIR/bench"
INDIR=$(ls -d "$US_DIR"/00_charmm_gui/T1-charmm-gui-*/gromacs)
NSTEPS=20000                       # 40 ps,足够让性能计数器稳定

mkdir -p "$WORK"; cd "$WORK"
module load gromacs/2024.2_CUDA12.4

CARD=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1)
echo "=== [$(date)] 基准测试 on $(hostname) / ${CARD} ==="
echo "    体系: $(sed -n '2p' "$INDIR/step5_input.gro" | tr -d ' ') 原子"

# 用生产 mdp(无位置约束),因为窗口阶段才是成本大头
if [ ! -f bench.tpr ]; then
  sed -e "s/^nsteps.*/nsteps                  = ${NSTEPS}/" \
      -e "s/^nstxout-compressed.*/nstxout-compressed      = 100000/" \
      "$INDIR/step7_production.mdp" > bench.mdp
  gmx grompp -f bench.mdp -o bench.tpr -c "$INDIR/step5_input.gro" \
             -p "$INDIR/topol.top" -n "$INDIR/index.ndx" -maxwarn 1 >/dev/null 2>&1
fi

printf "\n%-6s %-28s %12s %10s\n" "核数" "offload 设置" "ns/day" "耗时(s)"
printf -- "------------------------------------------------------------\n"
RESULT=$WORK/bench_results.txt; : > "$RESULT"

for NT in 2 4 8 16; do
  for MODE in plain offload; do
    case $MODE in
      plain)   OPT="-nb gpu -pme gpu" ;;
      offload) OPT="-nb gpu -pme gpu -bonded gpu -update gpu" ;;
    esac
    tag="n${NT}_${MODE}"
    rm -f ${tag}.* 2>/dev/null || true
    t0=$(date +%s)
    if gmx mdrun -s bench.tpr -deffnm "$tag" ${OPT} -ntomp $NT -ntmpi 1 -pin on \
         -nsteps ${NSTEPS} >/dev/null 2>&1; then
      t1=$(date +%s)
      ns=$(awk '/Performance:/{print $2}' ${tag}.log | tail -1)
      printf "%-6s %-28s %12s %10s\n" "$NT" "$MODE" "${ns:-?}" "$((t1-t0))"
      echo "$NT $MODE ${ns:-0}" >> "$RESULT"
    else
      printf "%-6s %-28s %12s\n" "$NT" "$MODE" "失败"
      echo "$NT $MODE 0" >> "$RESULT"
    fi
    rm -f ${tag}.xtc ${tag}.trr ${tag}.edr ${tag}.cpt 2>/dev/null || true
  done
done

echo
echo "=== 计费分析(内存按实测 MaxRSS 0.4 GB,申请 2 GB 留 5 倍余量)==="
python3 - "$RESULT" <<'PY'
import sys
rows=[l.split() for l in open(sys.argv[1]) if l.split()[2] not in ("0","?")]
if not rows: sys.exit("无有效结果")
MEM=2.0                      # 申请的内存 GB
print(f"{'核数':<5} {'模式':<9} {'ns/day':>9} {'单位/小时':>10} {'单位/ns':>10} {'相对最优':>9}")
print("-"*58)
out=[]
for nt,mode,ns in rows:
    nt=int(nt); ns=float(ns)
    cost_hr = nt*1.0 + MEM*2.0 + 1*2.0
    cost_ns = cost_hr*24/ns
    out.append((cost_ns, nt, mode, ns, cost_hr))
best=min(o[0] for o in out)
for cost_ns,nt,mode,ns,cost_hr in sorted(out):
    print(f"{nt:<5} {mode:<9} {ns:>9.1f} {cost_hr:>10.1f} {cost_ns:>10.2f} {cost_ns/best:>8.2f}x")
c,nt,mode,ns,hr=sorted(out)[0]
print(f"\n>>> 最省: {nt} 核 + {mode}  ({ns:.1f} ns/day, {c:.2f} 单位/ns)")
print(f">>> 全套窗口 26窗 x 50ns x 4体系 = 5200 ns -> {c*5200:.0f} 计费单位,"
      f" 墙钟 {5200/ns:.1f} GPU-天")
PY
echo "=== [$(date)] 基准测试完成 ==="
