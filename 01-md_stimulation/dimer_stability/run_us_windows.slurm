#!/usr/bin/env bash
#SBATCH --job-name=us_win
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --qos=normal
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=slurm_logs/%x_%A_%a.out
#SBATCH --error=slurm_logs/%x_%A_%a.err
#
# Dimer US step 2: one umbrella window per array task (15 ns scout).
#   Usage:  sbatch --array=0-26%5 --export=ALL,SYS=T3_US run_us_windows.slurm
# Reads windows.dat (win# center SMD-time), extracts the SMD frame at that time,
# grompps the fixed-umbrella restraint at that distance, runs 15 ns -> pullf.xvg for WHAM.
set -uo pipefail
D="${SYS:?"pass SYS=T3_US|T1_US via --export=ALL,SYS=..."}"
ROOT="/vast/projects/callab_procar_boyue/proCAR3_v1/01-md_stimulation/dimer_stability"
WDIR="$ROOT/$D"
i="$SLURM_ARRAY_TASK_ID"
read -r wi center tps <<< "$(sed -n "$((i+1))p" "$WDIR/windows.dat")"
W="$WDIR/win$(printf '%02d' "$i")"; mkdir -p "$W"; cd "$W" || exit 1
module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK:-8}"
GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntomp $NT -ntmpi 1"
echo "=== [$(date)] $D win$i center=$center nm (SMD t=$tps ps) on $(hostname) restart=${SLURM_RESTART_COUNT:-0} ==="

if [ ! -f umbrella.gro ]; then
  if [ ! -f start.gro ]; then
    printf "SOLU\nSYSTEM\n" | gmx trjconv -s "$WDIR/smd.tpr" -f "$WDIR/smd.xtc" \
        -n "$WDIR/chain_index.ndx" -dump "$tps" -pbc mol -center -o start.gro >trjconv.log 2>&1
  fi
  [ -f umbrella.tpr ] || gmx grompp -f "$WDIR/umbrella.mdp" -o umbrella.tpr \
      -c start.gro -p "$WDIR/topol.top" -n "$WDIR/chain_index.ndx" -maxwarn 20
  cpi=""; [ -f umbrella.cpt ] && cpi="-cpi umbrella.cpt"
  gmx mdrun -deffnm umbrella $GPU -px pullx.xvg -pf pullf.xvg -maxh 11.5 -cpt 5 $cpi
fi

if [ -f umbrella.gro ]; then echo "=== [$(date)] $D win$i DONE -> pullf.xvg for WHAM ==="
else echo "=== [$(date)] $D win$i segment ended early — requeue to continue ==="; fi
