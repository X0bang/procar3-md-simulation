#!/bin/bash
#SBATCH --job-name=procar_T1_resume
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --gres=gpu:P100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00

# Fallback only: resumes the T1 production run from its last checkpoint if run_md.slurm's
# production stage got killed (walltime, preemption, etc.) before reaching 100 ns.
# Not needed if run_md.slurm completes on its own.
# Run with: sbatch resume_production.slurm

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
OUTFILE="$TRIMER_DIR/outfile"

if [ ! -f "$OUTFILE/step7_production.cpt" ]; then
    echo "No checkpoint found at $OUTFILE/step7_production.cpt -- nothing to resume." >&2
    exit 1
fi

module load gromacs/2024.2_CUDA12.4

cd "$OUTFILE"

echo "=== [$(date)] Resuming production from checkpoint ==="
gmx mdrun -v -deffnm step7_production -cpi step7_production.cpt -noappend \
    -nb gpu -pme gpu -ntomp "${SLURM_CPUS_PER_TASK}" -ntmpi 1

echo "=== [$(date)] Done ==="
