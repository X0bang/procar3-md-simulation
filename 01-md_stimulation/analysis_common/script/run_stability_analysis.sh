#!/usr/bin/env bash
# Stability analysis pipeline for one proCAR trimer MD system.
#
# Computes the full metric set the project's decision tree depends on:
# RMSD, Rg, per-residue RMSF, per-chain RMSD/RMSF (C3-symmetry breaking check),
# buried SASA between the three chains, and hands off to helix_crossing_angle.py
# for the helix-crossing-angle calculation.
#
# Safe to re-run at any point during an in-progress production run (e.g. via cron)
# -- it always re-derives everything from outfile/step7_production.{tpr,xtc} and
# overwrites analysis/ outputs in place.
#
# Usage: run_stability_analysis.sh <trimer_dir> <nres_per_chain> [junction_trim]
#   trimer_dir      e.g. .../01-md_stimulation/trimer1
#   nres_per_chain  residues per chain: T1=29 T2=30 T3=30 T4=31
#   junction_trim   residues to exclude from each chain terminus before helix-axis
#                    fitting (homology-modeled junction residues, not part of the
#                    designed TM helix); default 3
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <trimer_dir> <nres_per_chain> [junction_trim=3]" >&2
  exit 1
fi

TRIMER_DIR=$(readlink -f "$1")
NRES_PER_CHAIN=$2
JUNCTION_TRIM=${3:-3}

INFILE="$TRIMER_DIR/infile"
OUTFILE="$TRIMER_DIR/outfile"
ANALYSIS="$TRIMER_DIR/analysis"
TPR="$OUTFILE/step7_production.tpr"
XTC="$OUTFILE/step7_production.xtc"
NDX="$INFILE/index.ndx"
CHAIN_NDX="$ANALYSIS/chain_index.ndx"
MD_PY="/home/users/allstaff/zhang.boy/.conda/envs/md_env/bin/python3"

for f in "$TPR" "$XTC" "$NDX"; do
  [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done
mkdir -p "$ANALYSIS"

module purge >/dev/null 2>&1 || true
module load gromacs/2024.2_CUDA12.4 >/dev/null 2>&1

echo "== [$TRIMER_DIR] 1/8: PBC fix (nojump -> mol/center) =="
gmx trjconv -s "$TPR" -f "$XTC" -n "$NDX" -pbc nojump \
  -o "$ANALYSIS/_nojump.xtc" <<< "0" >/dev/null 2>&1
gmx trjconv -s "$TPR" -f "$ANALYSIS/_nojump.xtc" -n "$NDX" -pbc mol -center \
  -o "$ANALYSIS/protein_centered.xtc" <<< $'0\n0' >/dev/null 2>&1
rm -f "$ANALYSIS/_nojump.xtc"

CENTERED="$ANALYSIS/protein_centered.xtc"

# SOLU-only reference structure (matches protein_centered.xtc's atom count/order)
# so MDAnalysis has a topology it can actually pair with this trajectory.
gmx trjconv -s "$TPR" -f "$CENTERED" -n "$NDX" -dump 0 \
  -o "$ANALYSIS/protein_ref.gro" <<< "0" >/dev/null 2>&1

echo "== 2/8: whole-trimer RMSD =="
gmx rms -s "$TPR" -f "$CENTERED" -n "$NDX" \
  -o "$ANALYSIS/rmsd_total.xvg" <<< $'0\n0' >/dev/null 2>&1

echo "== 3/8: whole-trimer Rg =="
gmx gyrate -s "$TPR" -f "$CENTERED" -n "$NDX" \
  -o "$ANALYSIS/gyrate_total.xvg" <<< "0" >/dev/null 2>&1

echo "== 4/8: whole-trimer per-residue RMSF =="
gmx rmsf -s "$TPR" -f "$CENTERED" -n "$NDX" -res \
  -o "$ANALYSIS/rmsf_total.xvg" <<< "0" >/dev/null 2>&1

echo "== 5/8: build per-chain index groups (chA/chB/chC) =="
SOLU_NATOMS=$(awk '/\[ SOLU \]/{f=1;next} /\[/{f=0} f' "$NDX" | tr -s ' \n' '\n' | grep -c '[0-9]')
CHUNK=$((SOLU_NATOMS / 3))
C1=$CHUNK
C2=$((2 * CHUNK))
C3=$SOLU_NATOMS
printf "a 1-%d\nname 5 chA\na %d-%d\nname 6 chB\na %d-%d\nname 7 chC\nq\n" \
  "$C1" "$((C1 + 1))" "$C2" "$((C2 + 1))" "$C3" \
  | gmx make_ndx -f "$TPR" -n "$NDX" -o "$CHAIN_NDX" >/dev/null 2>&1

echo "== 6/8: per-chain RMSD / RMSF (symmetry-breaking check) =="
declare -A CHAIN_GRP=( [chA]=5 [chB]=6 [chC]=7 )
for chain in chA chB chC; do
  g=${CHAIN_GRP[$chain]}
  gmx rms -s "$TPR" -f "$CENTERED" -n "$CHAIN_NDX" \
    -o "$ANALYSIS/rmsd_${chain}.xvg" <<< "$g"$'\n'"$g" >/dev/null 2>&1
  gmx rmsf -s "$TPR" -f "$CENTERED" -n "$CHAIN_NDX" -res \
    -o "$ANALYSIS/rmsf_${chain}.xvg" <<< "$g" >/dev/null 2>&1
done

echo "== 7/8: buried SASA between chains =="
# Per-chain exposed area *within* the intact complex (single pass, shows if one
# chain becomes progressively more solvent-exposed = losing interface contact).
gmx sasa -s "$TPR" -f "$CENTERED" -n "$CHAIN_NDX" -surface 0 -output "5;6;7" \
  -o "$ANALYSIS/sasa_total_and_perchain.xvg" >/dev/null 2>&1

# True buried SASA = sum(each chain's SASA if it were alone) - SASA(intact trimer).
gmx sasa -s "$TPR" -f "$CENTERED" -n "$NDX" -surface 0 \
  -o "$ANALYSIS/sasa_complex.xvg" >/dev/null 2>&1
for chain in chA chB chC; do
  g=${CHAIN_GRP[$chain]}
  gmx trjconv -s "$TPR" -f "$CENTERED" -n "$CHAIN_NDX" \
    -o "$ANALYSIS/_${chain}_only.xtc" <<< "$g" >/dev/null 2>&1
  gmx trjconv -s "$TPR" -f "$CENTERED" -n "$CHAIN_NDX" -dump 0 \
    -o "$ANALYSIS/_${chain}_only.gro" <<< "$g" >/dev/null 2>&1
  gmx sasa -s "$ANALYSIS/_${chain}_only.gro" -f "$ANALYSIS/_${chain}_only.xtc" \
    -surface 0 -o "$ANALYSIS/sasa_isolated_${chain}.xvg" >/dev/null 2>&1
  rm -f "$ANALYSIS/_${chain}_only.xtc" "$ANALYSIS/_${chain}_only.gro"
done

# Combine isolated + complex SASA into a buried-SASA time series (plain paste by row index; all four xvgs share the same frame count/dt).
paste \
  <(grep -v '^[#@]' "$ANALYSIS/sasa_isolated_chA.xvg") \
  <(grep -v '^[#@]' "$ANALYSIS/sasa_isolated_chB.xvg") \
  <(grep -v '^[#@]' "$ANALYSIS/sasa_isolated_chC.xvg") \
  <(grep -v '^[#@]' "$ANALYSIS/sasa_complex.xvg") \
  | awk '{printf "%10.3f %10.3f\n", $1, ($2+$4+$6-$8)}' \
  > "$ANALYSIS/sasa_buried.xvg"

echo "== 8/8: helix crossing angle (MDAnalysis) =="
"$MD_PY" "$(dirname "$0")/helix_crossing_angle.py" \
  --top "$ANALYSIS/protein_ref.gro" --traj "$CENTERED" \
  --nres-per-chain "$NRES_PER_CHAIN" --natoms-per-chain "$CHUNK" \
  --junction-trim "$JUNCTION_TRIM" \
  --out "$ANALYSIS/helix_crossing_angle.csv"

echo "Done. Outputs in $ANALYSIS"
