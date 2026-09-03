#!/bin/bash
# 平衡核验驱动:先对四体系 relax 轨迹去PBC(-pbc mol -center),再跑 verify_equil.py。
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
BASE="$PROJECT_ROOT/02-umbrella_sampling"
module load gromacs/2024.2_CUDA12.4 >/dev/null 2>&1

for T in T1 T2 T3 T4; do
  d="$BASE/01_equilibration/$T"
  ndx=$(ls "$BASE"/00_charmm_gui/${T}-charmm-gui-*/gromacs/index.ndx)
  if [ ! -f "$d/relax_fixed.xtc" ]; then
    echo "== $T: trjconv -pbc mol -center =="
    printf "SOLU\nSystem\n" | gmx trjconv -s "$d/step7_relax.tpr" -f "$d/step7_relax.xtc" \
        -n "$ndx" -pbc mol -center -o "$d/relax_fixed.xtc" >/dev/null 2>&1
  fi
done

echo "== 运行 MDAnalysis 核验 =="
~/.conda/envs/md_env/bin/python3 "$BASE/script/verify_equil.py"

# 清理临时去PBC轨迹(可留可删;留着 SMD 检查也能用,这里删掉省空间)
for T in T1 T2 T3 T4; do rm -f "$BASE/01_equilibration/$T/relax_fixed.xtc"; done
