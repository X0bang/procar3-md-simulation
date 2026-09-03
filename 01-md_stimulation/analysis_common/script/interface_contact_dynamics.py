#!/usr/bin/env python3
"""Does the designed trimer interface (from static_interface_contacts.py) hold up over the MD trajectory?

Tracks, for the fixed set of interface residues identified purely from the static (pre-membrane,
exactly-C3-symmetric) assembly model -- i.e. static_interface_contacts.py's own "in_contact" column, taken as-is,
with no further manual re-tiering -- the minimum heavy-atom distance from each residue to the other two chains at
every frame of the production trajectory. Reports early-vs-late (first/last N ns) contact occupancy per residue
per chain (kept separate, not averaged, to catch one chain drifting off while the other two stay docked -- same
reasoning as this project's existing per-chain RMSD/RMSF/SASA analyses), and flags contacts that are "lost"
(occupancy > 0.7 early and < 0.2 late).

Every residue in the static list is treated uniformly here: there is no privileged "core" subset and no
pre-selected residues used for any headline summary number. Any system-level stability comparison (mean
occupancy, lost-contact count) must be computed downstream from the full per-residue-per-chain output in
--out-summary, across the *entire* static list -- not from a hand-picked subgroup.

Deliberately NOT doing (see project decision record): interface-restricted RMSD (redundant with contact
occupancy, less informative), H-bond/salt-bridge analysis (these are hydrophobic/aromatic interfaces with no
polar static baseline), block-averaged/autocorrelation-corrected uncertainty (false precision for a single MD
replicate per system), and a dynamic-contact-discovery/reconciliation pass (a distinct question -- "did the
static model miss anything" -- kept separate so it can't blur the static-vs-dynamic distinction here).

Run with the md_env conda environment (MDAnalysis + numpy).
"""
import argparse
import csv

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import distance_array

CHAIN_LABELS = ["chA", "chB", "chC"]


def parse_int_list(s):
    return sorted({int(x) for x in s.split(",") if x.strip()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--top", required=True, help="topology matching --traj's atom count (e.g. protein_ref.gro)")
    ap.add_argument("--traj", required=True, help="e.g. protein_centered.xtc")
    ap.add_argument("--nres-per-chain", type=int, required=True)
    ap.add_argument("--natoms-per-chain", type=int, required=True)
    ap.add_argument(
        "--interface-residues",
        required=True,
        help="comma-separated local resids -- must be exactly static_interface_contacts.py's in_contact=True list",
    )
    ap.add_argument("--cutoff", type=float, default=0.45, help="heavy-atom contact cutoff, nm (default 0.45 = 4.5 A)")
    ap.add_argument("--early-ns", type=float, default=100.0, help="length of the early window, ns")
    ap.add_argument("--late-ns", type=float, default=100.0, help="length of the late window, ns")
    ap.add_argument("--out-timeseries", required=True, help="per-frame distance for interface residues only")
    ap.add_argument("--out-summary", required=True, help="per-residue early/late occupancy + lost flag")
    args = ap.parse_args()

    interface_residues = parse_int_list(args.interface_residues)
    nres = args.nres_per_chain

    u = mda.Universe(args.top, args.traj)
    if u.atoms.n_atoms != 3 * args.natoms_per_chain:
        raise RuntimeError(
            f"expected {3 * args.natoms_per_chain} atoms (3 x --natoms-per-chain), got {u.atoms.n_atoms}"
        )

    chain_heavy = []
    for i in range(3):
        chain_atoms = u.atoms[i * args.natoms_per_chain : (i + 1) * args.natoms_per_chain]
        chain_heavy.append(chain_atoms.select_atoms("not name H*"))

    # local-resid -> heavy-atom-index mask, per chain (residue numbering already reset to 1..nres_per_chain
    # per chain by the gmx trjconv extraction that produced --top/--traj, same assumption as helix_crossing_angle.py)
    chain_resid_idx = []
    for heavy in chain_heavy:
        resids = heavy.resids
        chain_resid_idx.append({r: np.where(resids == r)[0] for r in interface_residues})
        missing = [r for r in interface_residues if len(chain_resid_idx[-1][r]) == 0]
        if missing:
            raise RuntimeError(f"chain has no heavy atoms for local resid(s) {missing}")

    dist_store = {c: {r: [] for r in interface_residues} for c in range(3)}
    times = []

    for ts in u.trajectory:
        times.append(ts.time)
        for c in range(3):
            others = [x for x in range(3) if x != c]
            other_pos = np.vstack([chain_heavy[o].positions for o in others])
            dmat = distance_array(chain_heavy[c].positions, other_pos) / 10.0  # Angstrom -> nm
            row_min = dmat.min(axis=1)
            for r, idx in chain_resid_idx[c].items():
                dist_store[c][r].append(row_min[idx].min())

    times = np.asarray(times, dtype=float)
    early_mask = times < args.early_ns * 1000.0
    late_mask = times >= (times[-1] - args.late_ns * 1000.0)

    with open(args.out_timeseries, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ps", "chain", "resid", "min_dist_nm"])
        for r in interface_residues:
            for c in range(3):
                col = dist_store[c][r]
                for t, d in zip(times, col):
                    w.writerow([f"{t:.1f}", CHAIN_LABELS[c], r, f"{d:.4f}"])

    summary_rows = []
    for r in interface_residues:
        for c in range(3):
            col = np.asarray(dist_store[c][r])
            early_occ = float(np.mean(col[early_mask] <= args.cutoff))
            late_occ = float(np.mean(col[late_mask] <= args.cutoff))
            lost = early_occ > 0.7 and late_occ < 0.2
            summary_rows.append(
                {
                    "chain": CHAIN_LABELS[c],
                    "resid": r,
                    "early_occupancy": early_occ,
                    "late_occupancy": late_occ,
                    "lost": lost,
                }
            )
    with open(args.out_summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["chain", "resid", "early_occupancy", "late_occupancy", "lost"])
        w.writeheader()
        w.writerows(summary_rows)

    # System-level summary computed uniformly across the FULL static list -- no privileged subset.
    mean_late_occ = sum(row["late_occupancy"] for row in summary_rows) / len(summary_rows)
    n_lost = sum(1 for row in summary_rows if row["lost"])
    print(f"{args.traj}: mean late-window occupancy across all {len(interface_residues)} static-list residues (x3 chains) = {mean_late_occ:.3f}")
    print(f"  contacts lost: {n_lost}/{len(summary_rows)}")


if __name__ == "__main__":
    main()
