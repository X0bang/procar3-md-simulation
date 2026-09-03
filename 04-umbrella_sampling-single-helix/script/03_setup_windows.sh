#!/bin/bash
# Stage 03 准备:从 SMD 路径为每个体系生成 窗口计划 + 开窗 mdp + 起始构象。
# 跑一次即可,然后提交 03_run_windows.slurm。
#
# 窗口方案(plan.md §5):z = 起点 → +2.5 nm,**全程 0.1 nm 间距** => 26 窗。
#   不用"相互作用区密、尾部疏"的混合网格 —— 跨界面处处有结构,粗网格会漏掉特征。
# 力常数 k = 1000 kJ/mol/nm²:σ = √(kT/k) ≈ 0.05 nm,窗口间距 0.1 nm = 2σ,重叠充足。
#
# ⚠️ 反应坐标的零点在**下叶磷平面**,不是膜心(原因见 02_run_smd.slurm 头部)。
#    所以窗口中心是绝对值(约 1.9 → 4.4 nm),读 PMF 时减去膜半厚 ~2.0 nm。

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
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"
US_DIR="$PROJECT_ROOT/04-umbrella_sampling-single-helix"
SPACING=0.1
SPAN=2.5              # 从起点往外拉的总跨度(nm)
WIN_NS=50

module load gromacs/2024.2_CUDA12.4 2>/dev/null || true

for T in T1 T2 T3 T4; do
  SMD="$US_DIR/02_smd/$T"
  WDIR="$US_DIR/03_umbrella_windows/$T"; mkdir -p "$WDIR"
  # 幂等保护:窗口已经开跑之后再重跑本脚本,会覆盖 windows.dat 而无人察觉,
  # 导致新旧窗口中心不一致。有已完成的窗口就拒绝重算。
  # 幂等保护:只要 windows.dat 已存在就不再重算。
  # ⚠️ 原先的判据是"有窗口跑完(umbrella.gro 存在)才拒绝",但窗口要跑 50 ns 才有 .gro,
  #    在那之前重跑本脚本会**静默覆盖 windows.dat 和 winN.gro** —— 若 SMD 期间被重算过,
  #    新旧窗口中心就不一致,而正在跑的窗口用的是旧 tpr,无人察觉。
  if [ -f "$WDIR/windows.dat" ]; then
    echo "⏭  $T: windows.dat 已存在($(wc -l < "$WDIR/windows.dat") 窗),不重算(要重来请先删 $WDIR)"; continue
  fi
  if ! { [ -f "$SMD/smd.log" ] && grep -q "Finished mdrun" "$SMD/smd.log"; }; then
    echo "⏭  $T: SMD 尚未完成,跳过"; continue
  fi

  # ---- 1) 窗口计划:等间距 0.1 nm,为每个中心找最接近的 SMD 帧 ----
  python3 - "$SMD/pullx.xvg" "$WDIR/windows.dat" "$SPACING" "$SPAN" <<'PY'
import sys
px, out, sp, span = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
rows=[l.split() for l in open(px) if l[0] not in '#@']
# ⚠️ pullx.xvg 第 2 列是反应坐标 —— 但只在 mdp 里没有 pull-print-* 时成立。
#    若有人加了 pull-print-ref-value=yes,第 2 列会变成参考值、第 3 列才是坐标,
#    下面的取值会静默取错。所以先断言列数。
ncol = len(rows[0])
if ncol != 2:
    raise SystemExit(f"pullx.xvg 有 {ncol} 列(预期 2)—— 可能开了 pull-print-*,列含义变了,请人工确认")
a=[(float(r[0]), float(r[1])) for r in rows if len(r)>=2]
t=[x[0] for x in a]; d=[x[1] for x in a]
d0=round(d[5],1)                      # 避开首行 artifact
centers=[]
x=d0
while x <= d0+span+1e-9:
    centers.append(round(x,2)); x+=sp
with open(out,'w') as f:
    for i,c in enumerate(centers):
        j=min(range(len(d)), key=lambda k: abs(d[k]-c))
        # ⚠️ 关键断言:SMD 若没真的拉到最外侧中心,argmin 会**静默返回最后一帧** ——
        #    于是最外几个窗口从同一构象起步、且离各自中心极远,初始约束力巨大。
        #    而 `trjconv -dump` 对超出轨迹末尾的时刻同样静默返回最后一帧,
        #    所以这个断言是唯一的防线。
        #    把螺旋从膜里往外拔的阻力远大于侧向分离,坐标滞后于参考很常见,
        #    完全可能吃掉脚本留的 0.5 nm 余量。
        if abs(d[j]-c) > 0.05:
            raise SystemExit(
                f"❌ 窗口 {i} 中心 {c:.2f} nm 在 SMD 路径上找不到匹配帧"
                f"(最近的是 {d[j]:.3f} nm,差 {abs(d[j]-c):.3f})。"
                f"SMD 实际只覆盖到 {max(d):.3f} nm —— 需要延长 SMD 或收窄窗口范围。")
        f.write(f"{i} {c:.2f} {t[j]:.0f}\n")
print(f"  {len(centers)} 窗口: {centers[0]:.2f} -> {centers[-1]:.2f} nm")
PY

  # ---- 2) umbrella.mdp:复用 SMD 的 pull 块,rate 归零、延长到 50 ns、重生成速度 ----
  NS_STEPS=$(python3 -c "print(int($WIN_NS*1000/0.002))")
  sed -e "s/^nsteps.*/nsteps                  = ${NS_STEPS}   ;; ${WIN_NS} ns umbrella/" \
      -e 's/^pull-coord1-rate.*/pull-coord1-rate        = 0.0        ;; 固定窗口/' \
      -e 's/^nstxout-compressed.*/nstxout-compressed      = 250000     ;; 500 ps\/frame/' \
      -e 's/^continuation.*/continuation            = no/' \
      "$SMD/smd.mdp" > "$WDIR/umbrella.mdp"
  # 每个窗口独立重生成速度 —— 否则所有窗口共享 SMD 的速度场,样本不独立
  printf '\ngen-vel                 = yes\ngen-temp                = 310.15\ngen-seed                = -1\n' >> "$WDIR/umbrella.mdp"
  cp -f "$SMD/pull_index.ndx" "$WDIR/"

  # ---- 3) 抽取每个窗口的起始构象 ----
  while read -r i c tt; do
    [ -f "$WDIR/win${i}.gro" ] && continue
    gmx trjconv -s "$SMD/smd.tpr" -f "$SMD/smd.xtc" -dump "$tt" -o "$WDIR/win${i}.gro" \
        >/dev/null 2>&1 <<< "System"
  done < "$WDIR/windows.dat"
  n=$(ls "$WDIR"/win*.gro 2>/dev/null | wc -l)
  echo "$T: windows.dat + umbrella.mdp + ${n} 个起始构象 -> $WDIR"
done

echo
echo "提交示例(体系逐个来,别一次全上):"
echo "  N=\$(wc -l < $US_DIR/03_umbrella_windows/T1/windows.dat)"
echo "  bash script/submit.sh script/03_run_windows.slurm --export=ALL,SYS=T1 --array=0-\$((N-1))%6"
