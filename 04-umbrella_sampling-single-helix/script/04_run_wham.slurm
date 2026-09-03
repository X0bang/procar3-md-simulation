#!/bin/bash
#SBATCH --job-name=sh_wham
#SBATCH --account=wehi
#SBATCH --partition=regular
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=log/wham_%x_%j.out
#SBATCH --error=log/wham_%x_%j.err
#
# Stage 04:WHAM 合并所有窗口 -> PMF(z),读出 ΔG_insertion。
#
# 纯 CPU 作业,走 regular 分区(CPU=1.0/核、Mem=2.0/GiB,无 GPU 费用)。
#
# ⚠️ 反应坐标的零点在**下叶磷平面**,不是膜心(见 02_run_smd.slurm 头部)。
#    本脚本会输出两份 PMF:原始的(相对磷平面)和平移过的(相对膜心)。
#    平移量 = 该体系平衡后实测的 P–P 厚度 / 2,**逐体系单独算**,不用固定的 2.015。
#
# ⚠️ 相邻窗口的直方图重叠是 WHAM 的正确性闸门(plan.md §5)。
#    重叠不足时 WHAM **不会报错**,只会给出一条错误的 PMF —— 所以下面强制检查并在
#    不达标时以非零码退出。
#
# 用法: sbatch --job-name=wham_T1 --export=ALL,SYS=T1 script/04_run_wham.slurm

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
WDIR="$US_DIR/03_umbrella_windows/$SYS"
OUT="$US_DIR/04_wham/$SYS"; mkdir -p "$OUT"; cd "$OUT"

BEGIN_PS=5000        # 丢掉前 5 ns 弛豫(plan.md §5)
NBOOT=100            # bootstrap 次数

module load gromacs/2024.2_CUDA12.4

# ---- 1) 收集窗口,并逐个确认真的跑完了 ----
: > tpr-files.dat; : > pullf-files.dat
NW=0; SKIPPED=""
while read -r i c tt; do
  R="$WDIR/win${i}"
  # 完成判据用 .gro(-maxh / 抢占都会留下 "Finished mdrun" 却不写 .gro)
  if [ -f "$R/umbrella.gro" ] && [ -f "$R/pullf.xvg" ]; then
    echo "$R/umbrella.tpr"  >> tpr-files.dat
    echo "$R/pullf.xvg"     >> pullf-files.dat
    NW=$((NW+1))
  else
    SKIPPED="$SKIPPED $i"
  fi
done < "$WDIR/windows.dat"

TOT=$(wc -l < "$WDIR/windows.dat")
echo "=== [$(date)] WHAM ${SYS}:${NW}/${TOT} 个窗口已完成 ==="
if [ -n "$SKIPPED" ]; then
  echo "❌ 未完成的窗口:${SKIPPED}"
  echo "   缺窗口会在 PMF 上留下没有采样覆盖的区间,WHAM 会用邻窗外推填补而**不报错**。"
  echo "   请先把这些窗口跑完再合并。"
  exit 1
fi

# ---- 2) 每个窗口的实际采样时长必须达标 ----
for f in $(cat pullf-files.dat); do
  last=$(awk '!/^[#@]/{t=$1} END{print t+0}' "$f")
  awk -v l="$last" -v f="$f" 'BEGIN{if(l<49000){printf "❌ %s 只采样到 %.0f ps(应 50000)\n",f,l; exit 1}}' || exit 1
done
echo "  ✓ 所有窗口采样时长达标"

# ---- 3) WHAM ----
gmx wham -it tpr-files.dat -if pullf-files.dat \
         -o pmf.xvg -hist hist.xvg -unit kCal \
         -b $BEGIN_PS -bsres bsResult.xvg -bsprof bsProfs.xvg \
         -nBootstrap $NBOOT -bs-method b-hist 2>&1 | tee wham.log

# ---- 4) 直方图重叠检查(WHAM 的正确性闸门)----
~/.conda/envs/md_env/bin/python3 - hist.xvg "$WDIR/windows.dat" <<'PY'
import sys, numpy as np
rows=[l.split() for l in open(sys.argv[1]) if l[0] not in '#@']
a=np.array([[float(x) for x in r] for r in rows])
x, H = a[:,0], a[:,1:]
n=H.shape[1]
print(f"\n=== 相邻窗口直方图重叠(WHAM 正确性闸门)===")
bad=[]
for i in range(n-1):
    ov = np.trapz(np.minimum(H[:,i],H[:,i+1]), x)
    ref= np.trapz(H[:,i], x)
    frac = ov/ref if ref>0 else 0
    tag = "" if frac>0.10 else "  <-- 偏低"
    if frac<=0.10: bad.append((i,i+1,frac))
    if i<5 or frac<=0.10 or i>=n-3:
        print(f"  窗 {i:2d}-{i+1:2d}: 重叠 {frac*100:5.1f}%{tag}")
if bad:
    print(f"\n❌ {len(bad)} 对相邻窗口重叠 < 10% —— PMF 在这些区间不可信。")
    print("   处理:在这些位置补窗口(减小间距),或延长相邻窗口的采样。")
    sys.exit(1)
print(f"\n✓ 全部 {n-1} 对相邻窗口重叠充足")
PY

# ---- 5) 零点平移:磷平面 -> 膜心 ----
~/.conda/envs/md_env/bin/python3 - "$US_DIR/01_equilibration/ref/$SYS/step7_relax_final.gro" <<'PY'
import sys, numpy as np
L=open(sys.argv[1]).read().splitlines(); n=int(L[1])
zs=[float(l[36:44]) for l in L[2:2+n]
    if l[10:15].strip()=="P" and l[5:10].strip() in ("POPC","POPE","POPS")]
zs=np.array(zs); mid=np.median(zs)
half=(zs[zs>mid].mean()-zs[zs<mid].mean())/2
print(f"\n实测膜半厚 = {half:.3f} nm(逐体系单独算,不用固定的 2.015)")
rows=[l for l in open("pmf.xvg")]
with open("pmf_from_center.xvg","w") as f:
    for l in rows:
        if l[0] in '#@': f.write(l); continue
        p=l.split()
        f.write(f"{float(p[0])-half:.4f}\t{p[1]}\n")
print("已写出 pmf_from_center.xvg(横轴 = 螺旋核心 COM 相对膜心的 z)")
PY

echo "=== [$(date)] WHAM ${SYS} 完成 -> $OUT ==="
echo "    pmf.xvg(相对磷平面) / pmf_from_center.xvg(相对膜心) / hist.xvg / bsResult.xvg"
echo "    ΔG_insertion = 膜心深阱相对界面平台的高度;只比 T1-T4 排序,不比绝对值。"
