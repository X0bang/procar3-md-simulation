#!/bin/bash
#SBATCH --job-name=procar_T1_md
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00

# Minimization -> 6-stage equilibration -> 500 ns production for the T1 trimer system.
# Run from anywhere with: sbatch run_md.slurm
# SLURM stdout/stderr land in ../log/; simulation outputs land in ../outfile/.

set -euo pipefail

_find_project_root() {
  local dir="$1"
  while [ "$dir" != "/" ]; do
    if [ -f "$dir/.procar3-root" ]; then
      echo "$dir"; return 0
    fi
    dir="$(dirname "$dir")"
  done
  echo "ERROR: could not locate proCAR3_v1 project root" >&2
  return 1
}
# sbatch copies this script into a spool directory before running it, so \${BASH_SOURCE[0]}-based
# path detection would resolve to /var/spool/slurmd/... instead of here -- SLURM_SUBMIT_DIR is the
# one guaranteed-real filesystem path available at runtime, so walk up from there instead.
PROJECT_ROOT="$(_find_project_root "$SLURM_SUBMIT_DIR")"
TRIMER_DIR="$PROJECT_ROOT/01-md_stimulation/trimer1"
LOG_DIR="$TRIMER_DIR/log"
mkdir -p "$LOG_DIR"
scontrol update JobId="$SLURM_JOB_ID" StdOut="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.out" StdErr="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.err" >/dev/null 2>&1 || true
INFILE="$TRIMER_DIR/infile"
OUTFILE="$TRIMER_DIR/outfile"

mkdir -p "$OUTFILE"

module load gromacs/2024.2_CUDA12.4

cd "$OUTFILE"

GPU_MDRUN_FLAGS="-nb gpu -pme gpu -ntomp ${SLURM_CPUS_PER_TASK} -ntmpi 1"

echo "=== [$(date)] Minimization ==="
gmx grompp -f "$INFILE/step6.0_minimization.mdp" -o step6.0_minimization.tpr \
    -c "$INFILE/step5_input.gro" -r "$INFILE/step5_input.gro" \
    -p "$INFILE/topol.top" -n "$INFILE/index.ndx"
gmx mdrun -v -deffnm step6.0_minimization -ntomp "${SLURM_CPUS_PER_TASK}" -ntmpi 1

echo "=== [$(date)] Equilibration ==="
prev=step6.0_minimization
for stage in 1 2 3 4 5 6; do
    istep=step6.${stage}_equilibration
    echo "--- ${istep} (continuing from ${prev}) ---"
    gmx grompp -f "$INFILE/${istep}.mdp" -o ${istep}.tpr \
        -c ${prev}.gro -r "$INFILE/step5_input.gro" \
        -p "$INFILE/topol.top" -n "$INFILE/index.ndx"
    gmx mdrun -v -deffnm ${istep} ${GPU_MDRUN_FLAGS}
    prev=${istep}
done

echo "=== [$(date)] Production (500 ns) ==="
gmx grompp -f "$INFILE/step7_production_500ns.mdp" -o step7_production.tpr \
    -c step6.6_equilibration.gro \
    -p "$INFILE/topol.top" -n "$INFILE/index.ndx"
gmx mdrun -v -deffnm step7_production ${GPU_MDRUN_FLAGS}

echo "=== [$(date)] Done ==="
