#!/usr/bin/env bash
#SBATCH --job-name=cg_equil
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=slurm_logs/%x_%j.out
#SBATCH --error=slurm_logs/%x_%j.err
#
# NOTE: --output/--error above are relative to the submission working directory (SLURM does not
# expand shell variables in #SBATCH directives) — always `sbatch` this script from
# 03-CG-MD/03_equilibration/ so slurm_logs/ resolves correctly, matching the sibling
# 02-umbrella_sampling slurm scripts' convention.
#
# Step 03 — EM + 2-stage equilibration for one (variant, replica), on a GPU node.
#   Usage:  sbatch run_equil.slurm T1 1
#
# Copies the built system from 02_build/<V>/<rep>/ (same dir depth, so topol.top's relative
# ../../../00_forcefield includes still resolve), builds the SOLU/MEMBRANE/SOLVENT tcoupl groups,
# then EM -> eq1 (10 fs) -> eq2 (20 fs). No position restraints: chains cannot diffuse the ~8 nm
# needed to assemble in <0.5 ns, so the geometry is preserved. (Production equilibration should add
# BB position restraints — regenerate step 01 with -p backbone.)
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
# Under sbatch the script executes from a spool copy, so BASH_SOURCE points there and the upward
# walk never finds .procar3-root. SLURM_SUBMIT_DIR (the dir sbatch was invoked from — always inside
# the project tree) is reliable; fall back to BASH_SOURCE only when run directly, not via sbatch.
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PROJECT_ROOT="$(_find_project_root "$SCRIPT_DIR")"

V="$1"; REP="$(printf 'rep%02d' "$2")"
HERE="$PROJECT_ROOT/03-CG-MD/03_equilibration"
ROOT="$(cd "$HERE/.." && pwd)"
SRC="$ROOT/02_build/$V/$REP"
OUT="$HERE/$V/$REP"
MDP="$HERE/mdp"

mkdir -p "$OUT"
cp "$SRC/system.gro" "$SRC/topol.top" "$SRC/PROA_0.itp" "$OUT/"
cd "$OUT"

module load gromacs/2024.2_CUDA12.4
# MARTINI uses reaction-field, not PME -> no -pme gpu (unlike the atomistic PME runs).
# -update cpu: this topology can't use GPU update groups (interdispersed constraints); the GPU-resident
# update+constrain path then deadlocks, so keep update/constraints on the CPU (nonbonded still on GPU).
GPU="-nb gpu -update cpu -ntomp ${SLURM_CPUS_PER_TASK:-8} -ntmpi 1"

# temperature-coupling groups (protein / lipids / water+ions)
gmx select -s system.gro -on index.ndx \
  -select '"SOLU" not resname POPC POPE POPS W NA CL' \
          '"MEMBRANE" resname POPC POPE POPS' \
          '"SOLVENT" resname W NA CL'

# -r <ref> supplies the position-restraint reference (protein backbone held while lipids/water pack)
gmx grompp -f "$MDP/em.mdp"  -c system.gro -r system.gro -p topol.top -n index.ndx -o em.tpr  -maxwarn 10
gmx mdrun  -deffnm em  -nb gpu -ntomp "${SLURM_CPUS_PER_TASK:-8}" -ntmpi 1

gmx grompp -f "$MDP/eq1.mdp" -c em.gro  -r em.gro  -p topol.top -n index.ndx -o eq1.tpr -maxwarn 10
gmx mdrun  -deffnm eq1 $GPU

gmx grompp -f "$MDP/eq2.mdp" -c eq1.gro -r eq1.gro -t eq1.cpt -p topol.top -n index.ndx -o eq2.tpr -maxwarn 10
gmx mdrun  -deffnm eq2 $GPU

gmx grompp -f "$MDP/eq3.mdp" -c eq2.gro -r eq2.gro -t eq2.cpt -p topol.top -n index.ndx -o eq3.tpr -maxwarn 10
gmx mdrun  -deffnm eq3 $GPU

echo "=== equilibration done: $OUT/eq3.gro ==="
