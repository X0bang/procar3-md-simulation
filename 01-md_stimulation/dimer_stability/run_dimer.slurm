#!/usr/bin/env bash
#SBATCH --job-name=aa_dimer
#SBATCH --account=wehi
#SBATCH --partition=gpuq
#SBATCH --qos=normal
#SBATCH --gres=gpu:A30:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=1-00:00:00
#SBATCH --output=slurm_logs/%x_%j.out
#SBATCH --error=slurm_logs/%x_%j.err
#
# All-atom A-B dimer stability test (CHARMM36m). One variant per job (T3 or T1).
#   Usage:  sbatch run_dimer.slurm T3      (sbatch from 01-md_stimulation/dimer_stability/)
# Carved from the equilibrated atomistic trimer (chain C removed); EM -> CHARMM-GUI 6-stage
# equilibration (heals the C-hole while restraining the dimer) -> 50 ns production.
set -uo pipefail
V="$1"
ROOT="/vast/projects/callab_procar_boyue/proCAR3_v1/01-md_stimulation/dimer_stability"
cd "$ROOT/$V" || exit 1
module load gromacs/2024.2_CUDA12.4
NT="${SLURM_CPUS_PER_TASK:-8}"

# --- EM ---
if [ ! -f em.gro ]; then
  gmx grompp -f step6.0_minimization.mdp -c dimer.gro -r dimer.gro -p topol.top -n index.ndx -o em.tpr -maxwarn 20
  gmx mdrun -deffnm em -nb gpu -ntmpi 1 -ntomp "$NT"
fi

# --- Equilibration step6.1 .. step6.6 (restraints ease off; -r dimer.gro) ---
prev=em
for s in 1 2 3 4 5 6; do
  if [ ! -f "eq${s}.gro" ]; then
    T=""; [ "$s" -gt 1 ] && T="-t ${prev}.cpt"
    gmx grompp -f "step6.${s}_equilibration.mdp" -c "${prev}.gro" $T -r dimer.gro -p topol.top -n index.ndx -o "eq${s}.tpr" -maxwarn 20
    gmx mdrun -deffnm "eq${s}" -nb gpu -pme gpu -ntmpi 1 -ntomp "$NT"
  fi
  prev="eq${s}"
done

# --- Production 50 ns (full GPU offload; atomistic PME so -pme gpu is fine) ---
if [ ! -f prod.tpr ]; then
  gmx grompp -f prod_50ns.mdp -c eq6.gro -t eq6.cpt -p topol.top -n index.ndx -o prod.tpr -maxwarn 20
fi
CPI=""; [ -f prod.cpt ] && CPI="-cpi prod.cpt"
gmx mdrun -deffnm prod $CPI -maxh 23.5 -cpt 5 -nb gpu -pme gpu -bonded gpu -update gpu -ntmpi 1 -ntomp "$NT"

if [ ! -f prod.gro ]; then
  echo "[$(date)] $V dimer: segment ended before 50 ns — resubmit to continue"
else
  echo "[$(date)] $V dimer production COMPLETE (50 ns)"
fi
