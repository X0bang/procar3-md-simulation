#!/bin/bash
# 伞形采样 Stage 03 准备:为四体系生成 窗口计划 windows.dat + 开窗 mdp umbrella.mdp + 链核心索引。
# 由 02_smd/T/{pullx.xvg,smd.mdp,chain_index.ndx} 派生。跑一次即可,然后提交 03_run_windows.slurm。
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
HOME_US="$PROJECT_ROOT/02-umbrella_sampling"
SCRATCH_US="$PROJECT_ROOT/02-umbrella_sampling"

for T in T1 T2 T3 T4; do
  WDIR="$SCRATCH_US/03_umbrella_windows/$T"; mkdir -p "$WDIR"

  # 1) 窗口计划:相互作用区(<2.5nm)每0.1nm,尾部每0.2nm;为每个中心找最近SMD帧
  ~/.conda/envs/md_env/bin/python3 - "$SCRATCH_US/02_smd/$T/pullx.xvg" "$WDIR/windows.dat" <<'PY'
import sys, numpy as np
px, out = sys.argv[1], sys.argv[2]
rows=[l.split() for l in open(px) if l[0] not in '#@']
a=np.array([[float(x) for x in q] for q in rows if len(q)>=2])
t,d = a[:,0], a[:,1]
d0=round(float(d[5]),1); dmax=float(d.max())          # d[5] 避开首行 artifact
cs=[]; x=d0
while x<=dmax+1e-6:
    cs.append(round(x,2)); x += 0.1 if x<2.5 else 0.2
with open(out,'w') as f:
    for i,c in enumerate(cs):
        j=int(np.argmin(np.abs(d-c)))
        f.write(f"{i} {c:.2f} {t[j]:.0f}\n")     # 窗号 中心(nm) SMD时刻(ps)
print(f"  {len(cs)} windows")
PY

  # 2) umbrella.mdp:复用 smd.mdp 的 pull 块,改 rate=0 / 30ns / 重生成速度 / 稀疏轨迹
  sed -e 's/^nsteps.*/nsteps                  = 15000000   ;; 30 ns umbrella/' \
      -e 's/^pull-coord1-rate.*/pull-coord1-rate        = 0.0        ;; fixed umbrella/' \
      -e 's/^nstxout-compressed.*/nstxout-compressed      = 500000     ;; 1 ns\/frame/' \
      -e 's/^continuation.*/continuation            = no/' \
      "$SCRATCH_US/02_smd/$T/smd.mdp" > "$WDIR/umbrella.mdp"
  printf '\ngen-vel                 = yes\ngen-temp                = 310.15\ngen-seed                = -1\n' >> "$WDIR/umbrella.mdp"

  # 3) 链核心索引(chAc/chBc/chCc/BCc + SOLU/MEMB/SOLV)
  cp "$SCRATCH_US/02_smd/$T/chain_index.ndx" "$WDIR/"

  echo "$T: $(wc -l < $WDIR/windows.dat) 窗口, umbrella.mdp + chain_index.ndx 就绪 -> $WDIR"
done
echo "准备完成。提交示例: sbatch --job-name=win_T1 --export=ALL,SYS=T1 --array=0-\$(( \$(wc -l < $SCRATCH_US/03_umbrella_windows/T1/windows.dat)-1 )) 03_run_windows.slurm"
