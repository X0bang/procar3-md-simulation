#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --mem=10G
#SBATCH --cpus-per-task=10
#SBATCH -p gpuq
#SBATCH --gres=gpu:1
#SBATCH --export=ALL

# Usage: sbatch --job-name=<system>_<state> run_one.slurm <fasta_path> <output_dir> <model_preset>
set -euo pipefail

# #SBATCH directives are parsed statically before this script runs, so the -o/-e log
# paths can't reference PROJECT_ROOT directly (and ${BASH_SOURCE[0]} is unreliable here
# too -- sbatch copies this script into a spool directory before execution). Instead,
# resolve PROJECT_ROOT from SLURM_SUBMIT_DIR (the real directory sbatch was invoked
# from, reliably set by Slurm) and redirect stdout/stderr at runtime via scontrol.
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
PROJECT_ROOT="$(_find_project_root "$SLURM_SUBMIT_DIR")"
LOG_DIR="$PROJECT_ROOT/01-md_stimulation/analysis_common/alphafold_multimer/log"
mkdir -p "$LOG_DIR"
scontrol update JobId="$SLURM_JOB_ID" StdOut="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.out" StdErr="$LOG_DIR/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.err" >/dev/null 2>&1 || true

FASTA="$1"
OUTDIR="$2"
MODEL_PRESET="$3"

module load alphafold/2.3.2

mkdir -p "$OUTDIR"

if [ "$MODEL_PRESET" = "multimer" ]; then
  run_alphafold.sh -o "$OUTDIR" -t 2024-01-01 -p reduced_dbs -m multimer -n 0,1,2,3,4 -i 1 -r best "$FASTA"
else
  run_alphafold.sh -o "$OUTDIR" -t 2024-01-01 -p reduced_dbs -m monomer_ptm -n 0,1,2,3,4 -r best "$FASTA"
fi
