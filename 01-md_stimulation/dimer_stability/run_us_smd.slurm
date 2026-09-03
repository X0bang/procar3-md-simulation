#!/usr/bin/env bash
#SBATCH --job-name=us_smd
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --qos=normal
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=1-12:00:00
#SBATCH --output=slurm_logs/%x_%j.out
#SBATCH --error=slurm_logs/%x_%j.err
#
# Dimer US step 1: EM -> 6-stage equil (restrained) -> 30 ns relax (heal C-hole) -> 8 ns SMD.
# Produces pullx.xvg + smd.xtc for umbrella-window setup.  One variant dir per job.
#   Usage:  sbatch run_us_smd.slurm T3_US       (sbatch from 01-md_stimulation/dimer_stability/)
set -uo pipefail
D="$1"
ROOT="/vast/projects/callab_procar_boyue/proCAR3_v1/01-md_stimulation/dimer_stability"
cd "$ROOT/$D" || exit 1
module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK:-8}"
GPU="-nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp $NT"

# --- EM ---
if [ ! -f em.gro ]; then
  gmx grompp -f step6.0_minimization.mdp -c dimer.gro -r dimer.gro -p topol.top -n chain_index.ndx -o em.tpr -maxwarn 20
  gmx mdrun -deffnm em -nb gpu -ntmpi 1 -ntomp "$NT"
fi

# --- Equilibration step6.1 .. step6.6 (restrained; -r dimer.gro) ---
prev=em
for s in 1 2 3 4 5 6; do
  if [ ! -f "eq${s}.gro" ]; then
    T=""; [ "$s" -gt 1 ] && T="-t ${prev}.cpt"
    gmx grompp -f "step6.${s}_equilibration.mdp" -c "${prev}.gro" $T -r dimer.gro -p topol.top -n chain_index.ndx -o "eq${s}.tpr" -maxwarn 20
    gmx mdrun -deffnm "eq${s}" $GPU
  fi
  prev="eq${s}"
done

# --- 30 ns unrestrained relax (heals the C-hole, settles A-B dimer) ---
if [ ! -f relax.gro ]; then
  [ -f relax.tpr ] || gmx grompp -f step7_relax.mdp -c eq6.gro -t eq6.cpt -p topol.top -n chain_index.ndx -o relax.tpr -maxwarn 20
  CPI=""; [ -f relax.cpt ] && CPI="-cpi relax.cpt"
  gmx mdrun -deffnm relax $CPI -maxh 35 -cpt 5 $GPU
fi

# --- 8 ns SMD: pull chA core away from chB core, in-plane; generates pullx.xvg ---
if [ ! -f smd.gro ]; then
  [ -f smd.tpr ] || gmx grompp -f smd.mdp -c relax.gro -t relax.cpt -p topol.top -n chain_index.ndx -o smd.tpr -maxwarn 20
  CPI=""; [ -f smd.cpt ] && CPI="-cpi smd.cpt"
  gmx mdrun -deffnm smd $CPI -maxh 35 -cpt 5 -pf smd_pullf.xvg -px smd_pullx.xvg $GPU
fi

if [ -f smd.gro ]; then echo "[$(date)] $D: relax+SMD COMPLETE -> smd_pullx.xvg ready for window setup"
else echo "[$(date)] $D: segment ended early — resubmit to continue"; fi
