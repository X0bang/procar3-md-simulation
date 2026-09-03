#!/bin/bash
# 窗口收敛检查 —— 自适应停止的判据。
#
# 做法:把每个窗口已有的采样切成**前后两块**,各自独立跑一次 WHAM,比较两条 PMF。
#   两条分不开 => 后半段没有带来新信息 => 已收敛,可以停。
#   这比"跑满预定时长"更省:收敛快的体系不用陪着慢的一起跑。
#
# ⚠️ 两个必须同时满足的条件,缺一不可:
#   1. **相邻窗口直方图重叠 > 10%** —— 重叠不足时 WHAM 不报错、只给错的 PMF。
#      这一条与收敛无关:再长的采样也补不上窗口间距选错。
#   2. **前后两块的 PMF 差 < 判据** —— 这才是收敛。
#
# ⚠️ 本项目有个已知的慢模(§3.4:KRG 全程穿过疏水核),它可能让两块**看起来**一致
#    而实际都困在同一个亚稳态里。所以收敛通过**不代表**结果可信,还需要 §7.2 的
#    正反拉迟滞检验。本脚本只回答"要不要继续跑",不回答"结果对不对"。
#
# 用法: bash script/check_convergence.sh T2 [判据kcal/mol,默认0.5]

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
SYS=${1:?用法: $0 <T1|T2|T3|T4> [判据]}
TOL=${2:-0.5}
WDIR="$US_DIR/03_umbrella_windows/$SYS"
WORK="$US_DIR/conv/$SYS"; mkdir -p "$WORK"; cd "$WORK"

module load gromacs/2024.2_CUDA12.4 2>/dev/null

# ---- 收集窗口,并找出所有窗口都达到的最短采样时长 ----
: > tpr.dat; : > pf.dat
MIN=999999; N=0; MISS=""
while read -r i c tt; do
  R="$WDIR/win${i}"
  if [ -f "$R/pullf.xvg" ]; then
    # ⚠️ 必须 NF>=2 且取最大值,不能直接读末行。
    #    窗口正在跑时 pullf.xvg 末行常常是半行(实测:"13870.0000" 只写出 "1387"),
    #    直接取 $1 会把一个 13.9 ns 的窗口读成 1.4 ns。这里 MIN 决定了整个收敛判据的
    #    时间区间,读小了会让脚本拒绝判断,读法不稳还会让判据在两次调用间跳动。
    last=$(awk '!/^[#@]/ && NF>=2 && $1+0>m {m=$1+0} END{print int(m)}' "$R/pullf.xvg")
    [ "$last" -lt "$MIN" ] && MIN=$last
    echo "$R/umbrella.tpr" >> tpr.dat; echo "$R/pullf.xvg" >> pf.dat; N=$((N+1))
  else
    MISS="$MISS $i"
  fi
done < "$WDIR/windows.dat"

TOT=$(wc -l < "$WDIR/windows.dat")
echo "=== ${SYS} 收敛检查 ==="
echo "  窗口 ${N}/${TOT} 有数据$([ -n "$MISS" ] && echo ",缺:${MISS}")"
echo "  所有窗口共同覆盖到 ${MIN} ps = $(python3 -c "print(f'{$MIN/1000:.1f}')") ns"
[ "$N" -eq "$TOT" ] || { echo "  ⏭ 还有窗口没数据,先不判"; exit 2; }
# ⚠️ 门槛从 12 ns 提到 26 ns:丢弃段现在是 10 ns(见下),再要两块各 ≥8 ns 才有意义。
[ "$MIN" -ge 26000 ] || { echo "  ⏭ 最短的窗口才 $(python3 -c "print(f'{$MIN/1000:.1f}')") ns,不足 26 ns(=10 丢弃 + 2×8),太早"; exit 2; }

# ---- 切两块:丢掉前 EQ,剩下对半分 ----
# ⚠️ EQ=5000 是错的,2026-07-29 实测改为 10000。别改回去。
#    正反拉迟滞检验的四点序列(T2,26 窗,两向同时间窗):
#      丢弃 5 ns  窗长 4.5 -> 终点差 11.37 kcal/mol
#      丢弃 5 ns  窗长 6.5 -> 终点差  8.65
#      丢弃 7 ns  窗长 4.5 -> 终点差  7.33
#      丢弃 10 ns 窗长 6.0 -> 终点差  **1.89**  <- 低于判据
#    正向落差一路降 56.7->47.3,反向几乎不动 45.3->45.4 => 迟滞几乎全部来自
#    **正向侧的起始构象残留**(正向窗口由 6 ns 快速 SMD 播种,带着"刚被撕开"的记忆)。
#    即:此前所有"未收敛"的判断都是在丢弃量不足的前提下做出的。
EQ=10000
HALF=$(( (MIN - EQ) / 2 ))
B1S=$EQ;            B1E=$((EQ+HALF))
B2S=$((EQ+HALF));   B2E=$MIN
echo "  前块 ${B1S}-${B1E} ps,后块 ${B2S}-${B2E} ps(各 $(python3 -c "print(f'{$HALF/1000:.1f}')") ns)"

for blk in 1 2; do
  eval "s=\$B${blk}S; e=\$B${blk}E"
  gmx wham -it tpr.dat -if pf.dat -o pmf_b${blk}.xvg -hist hist_b${blk}.xvg \
           -unit kCal -b $s -e $e >/dev/null 2>&1
done
gmx wham -it tpr.dat -if pf.dat -o pmf_all.xvg -hist hist_all.xvg \
         -unit kCal -b $EQ >/dev/null 2>&1

# ---- 比较 ----
~/.conda/envs/md_env/bin/python3 - "$TOL" <<'PY'
import numpy as np, sys, math
# numpy 2.x 把 np.trapz 改名为 np.trapezoid,旧名直接移除(不是 deprecate)。
# md_env 里是 numpy 2.x,所以必须这样取,否则脚本跑到重叠计算才炸 —— 而那时
# 前面的 PMF 比较已经打印出来了,看起来"跑过了",极易漏掉。
tz = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz
tol=float(sys.argv[1])
def rd(f):
    a=np.array([[float(v) for v in l.split()] for l in open(f) if l[0] not in '#@'])
    return a[:,0], a[:,1]
x1,y1=rd("pmf_b1.xvg"); x2,y2=rd("pmf_b2.xvg"); xa,ya=rd("pmf_all.xvg")
y2i=np.interp(x1,x2,y2)
# 两条 PMF 的零点各自任意,先对齐到各自最小值
y1-=y1.min(); y2i-=y2i.min()
d=np.abs(y1-y2i)
print(f"\n  前后两块 PMF 的差:最大 {d.max():.2f},均值 {d.mean():.2f} kcal/mol(判据 {tol})")

# 差异出现在**哪一段**决定了问题性质,必须打印出来:
#   集中在外端(高 z,界面)-> 躺平螺旋的取向简并没采够
#   集中在膜心(低 z)      -> §3.4 的 KRG 穿核慢模(水指/膜形变)
#   全程弥散              -> 单纯采样不足
print(f"  差异沿坐标分布(每段最大值,kcal/mol):")
nseg=6; edges=np.linspace(x1.min(), x1.max(), nseg+1)
for k in range(nseg):
    m=(x1>=edges[k])&(x1<=edges[k+1])
    if m.any():
        print(f"    {edges[k]:.2f}-{edges[k+1]:.2f} nm : {d[m].max():6.2f}"
              f"   {'#'*int(min(d[m].max(),12)*3)}")

# 重叠(与收敛无关的独立闸门)
h=np.array([[float(v) for v in l.split()] for l in open("hist_all.xvg") if l[0] not in '#@'])
X,H=h[:,0],h[:,1:]
ovs=[tz(np.minimum(H[:,i],H[:,i+1]),X)/max(tz(H[:,i],X),1e-12) for i in range(H.shape[1]-1)]
bad=[(i,v) for i,v in enumerate(ovs) if v<0.10]
print(f"  相邻窗口重叠:最小 {min(ovs)*100:.1f}%,{'全部 >10% ✓' if not bad else f'{len(bad)} 对不足 ❌'}")

print(f"\n  ΔG 读数(全段):阱深 {ya.max()-ya.min():.2f} kcal/mol"
      f"(膜心 {ya[0]:.2f} -> 外端 {ya[-1]:.2f})")
if bad:
    print("\n  ❌ 重叠不足 —— 与采样时长无关,是窗口间距问题。继续跑也解决不了。")
    sys.exit(1)
if d.max() < tol:
    print(f"\n  ✅ 已收敛(最大偏差 {d.max():.2f} < {tol})—— 可以停止该体系的窗口。")
    print("     ⚠️ 但收敛 ≠ 正确:§3.4 的 KRG 慢模可能让两块同困于一个亚稳态。")
    print("        停止前仍需 §7.2 的正反拉迟滞检验。")
    sys.exit(0)
print(f"\n  ⏳ 未收敛(最大偏差 {d.max():.2f} ≥ {tol})—— 继续跑。")
sys.exit(3)
PY
