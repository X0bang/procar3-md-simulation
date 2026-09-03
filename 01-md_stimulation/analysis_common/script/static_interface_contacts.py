#!/usr/bin/env python3
"""Static (single-frame) inter-chain contact analysis for a designed C3-symmetric trimer.

Unlike helix_crossing_angle.py (which works on the equilibrated/production MD trajectory),
this script works on the original pre-membrane, protein-only assembly PDB
(CHARRM-GUI-v2/charmm-gui-proCAR_T*-*/proCAR_T*_..._full_*aa.pdb) -- the rigid-body-symmetric
model the three chains were built from *before* CHARMM-GUI added hydrogens/lipids/water. Since
the three chains are identical sequence and related by an exact 3-fold rotation, the packing
interface is fixed at this design stage, not something that needs MD-trajectory averaging to find.

For each chain (A/B/C), for each residue, computes the minimum heavy-atom distance to the other
two chains combined. A residue is called "in contact" (interface residue) if that minimum
distance is below --cutoff (default 0.45 nm / 4.5 Angstrom, the standard heavy-atom
protein-protein-interface cutoff). Chain-to-chain agreement (A vs B vs C) doubles as a sanity
check that the model really is C3-symmetric.

Run with the md_env conda environment (MDAnalysis + numpy).
"""
import argparse
import csv

import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True, help="pre-membrane 3-chain assembly PDB (chains A/B/C)")
    ap.add_argument("--cutoff", type=float, default=0.45, help="heavy-atom contact cutoff, nm (default 0.45 = 4.5 A)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    u = mda.Universe(args.pdb)
    chains = {c: u.select_atoms(f"chainID {c}") for c in ("A", "B", "C")}
    for c, sel in chains.items():
        if len(sel) == 0:
            raise RuntimeError(f"chain {c}: no atoms found -- check chainID column in {args.pdb}")
    nres = {c: len(sel.residues) for c, sel in chains.items()}
    if len(set(nres.values())) != 1:
        raise RuntimeError(f"chains have different residue counts: {nres}")
    n = nres["A"]

    # PDB coordinates are in Angstrom; MDAnalysis distance_array returns Angstrom -- convert to nm.
    rows = []
    for local_resid in range(1, n + 1):
        per_chain_mindist = {}
        per_chain_resname = {}
        for c in ("A", "B", "C"):
            res_atoms = chains[c].residues[local_resid - 1].atoms
            other_chains = [x for x in ("A", "B", "C") if x != c]
            other_atoms = chains[other_chains[0]].atoms + chains[other_chains[1]].atoms
            d = distance_array(res_atoms.positions, other_atoms.positions).min() / 10.0  # A -> nm
            per_chain_mindist[c] = d
            per_chain_resname[c] = res_atoms.resnames[0]

        resnames = set(per_chain_resname.values())
        if len(resnames) != 1:
            raise RuntimeError(f"local resid {local_resid}: resname mismatch across chains: {per_chain_resname}")

        mean_dist = sum(per_chain_mindist.values()) / 3.0
        rows.append(
            (
                local_resid,
                per_chain_resname["A"],
                per_chain_mindist["A"],
                per_chain_mindist["B"],
                per_chain_mindist["C"],
                mean_dist,
                mean_dist <= args.cutoff,
            )
        )

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "resid",
                "resname",
                "min_dist_chA_nm",
                "min_dist_chB_nm",
                "min_dist_chC_nm",
                "mean_min_dist_nm",
                "in_contact",
            ]
        )
        w.writerows(rows)

    n_contact = sum(1 for r in rows if r[-1])
    print(f"{args.pdb}: {n_contact}/{n} residues in contact (cutoff {args.cutoff} nm)")


if __name__ == "__main__":
    main()
