#!/usr/bin/env python3
"""Per-frame TM helix-crossing-angle between the three chains of a proCAR trimer.

The SOLU-only trajectory/topology is a contiguous block of 3 equal-sized
chains (confirmed: total SOLU atom count is an exact multiple of 3 for all
four systems). gmx trjconv resets residue numbering to 1..nres_per_chain
within *each* chain when a subset like this is extracted, so chains are
identified by atom-index slice (--natoms-per-chain, computed by the caller
from index.ndx), and within each chain's slice residues 1..nres_per_chain
can be addressed directly. A few residues at each terminus were added during
homology modeling to close junction gaps (see project memory) and are not
part of the designed TM helix, so they are excluded via --junction-trim
before axis fitting.

For each frame, the "core" CA atoms of each chain are fit to a straight line
via SVD (first principal axis), oriented N->C consistently, and the acute
angle (0-90 deg) between each pair of chain axes is reported.

Run with the md_env conda environment (numpy + MDAnalysis).
"""
import argparse
import csv

import MDAnalysis as mda
import numpy as np


def helix_axis(positions):
    """First principal axis of a set of CA coordinates, pointing N->C."""
    centroid = positions.mean(axis=0)
    centered = positions - centroid
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    axis = vt[0]
    if np.dot(positions[-1] - positions[0], axis) < 0:
        axis = -axis
    return axis


def acute_angle_deg(v1, v2):
    cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    cos_theta = np.clip(cos_theta, -1.0, 1.0)
    theta = np.degrees(np.arccos(cos_theta))
    return min(theta, 180.0 - theta)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--top", required=True, help="topology matching --traj's atom count (e.g. a .gro dump)")
    ap.add_argument("--traj", required=True)
    ap.add_argument("--nres-per-chain", type=int, required=True)
    ap.add_argument("--natoms-per-chain", type=int, required=True)
    ap.add_argument("--junction-trim", type=int, default=3)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    u = mda.Universe(args.top, args.traj)
    if u.atoms.n_atoms != 3 * args.natoms_per_chain:
        raise RuntimeError(
            f"expected {3 * args.natoms_per_chain} atoms (3 x --natoms-per-chain), "
            f"got {u.atoms.n_atoms}"
        )
    lo, hi = 1 + args.junction_trim, args.nres_per_chain - args.junction_trim
    chain_sel = []
    for i in range(3):
        chain_atoms = u.atoms[i * args.natoms_per_chain : (i + 1) * args.natoms_per_chain]
        sel = chain_atoms.select_atoms(f"name CA and resid {lo}-{hi}")
        if len(sel) != (hi - lo + 1):
            raise RuntimeError(
                f"chain {i}: expected {hi - lo + 1} CA atoms for local resid {lo}-{hi}, got {len(sel)}"
            )
        chain_sel.append(sel)

    rows = []
    for ts in u.trajectory:
        axes = [helix_axis(sel.positions.astype(float)) for sel in chain_sel]
        ab = acute_angle_deg(axes[0], axes[1])
        bc = acute_angle_deg(axes[1], axes[2])
        ac = acute_angle_deg(axes[0], axes[2])
        rows.append((ts.time, ab, bc, ac, (ab + bc + ac) / 3.0))

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ps", "angle_AB_deg", "angle_BC_deg", "angle_AC_deg", "angle_mean_deg"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
