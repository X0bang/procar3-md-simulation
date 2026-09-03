#!/usr/bin/env bash
# Step 01 — martinize each proCAR protomer to MARTINI 3 CG.
#
# Per-monomer (NOT per-trimer) on purpose: with -eunit molecule the elastic network is confined to
# the single chain by construction, so it can never weld the three chains together (the cardinal
# CG-MD constraint — see plan.md / CLAUDE.md). Neutral caps (-nt) keep the isolated fragment from
# carrying N/C-terminal +-1 charges that don't exist in the full-length protein. Secondary structure
# is assigned manually from DSSP (see dssp_ss.py for why the -dssp integration can't be used here).
#
# Usage:  bash run_martinize.sh            # all variants T1..T4
#         bash run_martinize.sh T1         # a single variant
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INFILE="$HERE/../infile"
MART=~/.conda/envs/martini_env/bin/martinize2
PYDSSP=~/.conda/envs/md_env/bin/python3          # has Biopython
DSSP_ROOT=/stornext/System/data/software/rhel/9/base/structbio/dssp/4.4.11
MKDSSP="$DSSP_ROOT/bin/mkdssp"
export LIBRARY_PATH="$DSSP_ROOT/lib64:${LIBRARY_PATH:-}"

EF=500        # elastic bond force constant (kJ/mol/nm^2); softer than the 700 default
EU=0.9        # elastic bond upper cutoff (nm)

variants=("${@:-T1 T2 T3 T4}")
# shellcheck disable=SC2206
variants=(${variants[@]})

for V in "${variants[@]}"; do
  echo "=== $V ==="
  OUT="$HERE/$V"
  mkdir -p "$OUT"
  mono="$INFILE/$V/monomer.pdb"

  # 1) secondary structure via mmCIF -> mkdssp (v4-safe), one letter per residue
  SS="$("$PYDSSP" "$HERE/dssp_ss.py" "$mono" "$MKDSSP" "$OUT")"
  echo "  SS: $SS"

  # 2) martinize -> CG coordinates + per-chain itp
  # -p backbone: emit BB position restraints (guarded by #ifdef POSRES) for equilibration, so the
  # three chains stay put (~8 nm apart) while lipids/water pack; released in production.
  ( cd "$OUT" && "$MART" \
      -f "$mono" -x monomer_cg.pdb -o monomer_cg.top -name PROA \
      -ff martini3001 -ss "$SS" \
      -elastic -ef "$EF" -eu "$EU" -eunit molecule -nt \
      -p backbone -pf 1000 \
      2> martinize.log )
  # martinize2 emits rigid ring/side-chain links as k=1e6 bonds; make them real constraints so the
  # system is integrable at the production timestep (else it blows up at dt>=15 fs). See the script.
  "$PYDSSP" "$HERE/fix_stiff_bonds.py" "$OUT/PROA_0.itp"
  echo "  wrote $OUT/{monomer_cg.pdb,PROA_0.itp}"
done
