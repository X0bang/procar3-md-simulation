#!/usr/bin/env python3
"""Does a polar/charged residue patch cluster on one face of the TM helix, and if so, does that face
point toward the lipid (Rer1-quality-control-relevant) or toward the trimer core (already accounted for
by the interface analysis)?

Motivation: Briant et al. 2017 (PLoS One) found Rer1-mediated Golgi-to-ER retrieval is triggered by TMDs with
polar/charged residues clustered on one face of the helix (in a helical-wheel projection) -- e.g. CD8-TMD* had
5 polar residues grouped on one face. This script checks, per proCAR system, whether such a polar patch exists,
and whether it overlaps with the already-known trimer interface face (benign, protected from lipid by neighboring
chains) or the opposite, lipid-facing side (a possible Rer1-recognition signal).

Uses the same static, pre-membrane, exactly-C3-symmetric assembly model as static_interface_contacts.py (single
frame, chain A only, since the three chains are geometrically identical). The helix axis is fit the same way as
helix_crossing_angle.py's helix_axis() (SVD first principal axis, CA atoms). Each residue's angular position
around that axis is measured directly from the real 3D coordinates (not assumed as an idealized 100 deg/residue),
so this reflects the actual designed geometry, kinks included.

Run with the md_env conda environment (MDAnalysis + numpy).
"""
import argparse
import csv

import MDAnalysis as mda
import numpy as np

# Standard membrane-helix polar/nonpolar split: HYDROPHOBIC residues are cheap to face lipid;
# POLAR/CHARGED residues are thermodynamically costly to face lipid and are the residues Rer1-type
# quality control is reported to sense when clustered on one helix face.
HYDROPHOBIC = set("AVLIMFWCGP")
POLAR = set("STNQYHKRDE")


def helix_axis(positions):
    centroid = positions.mean(axis=0)
    centered = positions - centroid
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    axis = vt[0]
    if np.dot(positions[-1] - positions[0], axis) < 0:
        axis = -axis
    return centroid, axis


def residue_angles(ca_positions, centroid, axis):
    """Angle (deg) of each residue's radial direction from the helix axis, relative to residue 1's direction."""
    radial = []
    for pos in ca_positions:
        v = pos - centroid
        v_perp = v - np.dot(v, axis) * axis  # component perpendicular to the axis
        radial.append(v_perp / np.linalg.norm(v_perp))
    ref = radial[0]
    # build an orthonormal (ref, ref_perp) basis in the plane perpendicular to axis, to get a signed angle
    ref_perp = np.cross(axis, ref)
    ref_perp /= np.linalg.norm(ref_perp)
    angles = []
    for v in radial:
        x = np.dot(v, ref)
        y = np.dot(v, ref_perp)
        angles.append(np.degrees(np.arctan2(y, x)) % 360.0)
    return angles


def circular_mean_R(angles_deg):
    """Circular mean direction (deg) and resultant length R (0=spread uniformly, 1=perfectly clustered)."""
    rad = np.radians(angles_deg)
    c = np.mean(np.cos(rad))
    s = np.mean(np.sin(rad))
    R = np.hypot(c, s)
    mean_deg = np.degrees(np.arctan2(s, c)) % 360.0
    return mean_deg, R


def angular_diff(a, b):
    """Smallest difference between two angles (deg), 0-180."""
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True, help="pre-membrane 3-chain assembly PDB (chains A/B/C)")
    ap.add_argument("--interface-residues", required=True, help="comma-separated local resids, from static_interface_contacts.py's in_contact=True list")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    interface_residues = {int(x) for x in args.interface_residues.split(",") if x.strip()}

    u = mda.Universe(args.pdb)
    chainA = u.select_atoms("chainID A")
    ca = chainA.select_atoms("name CA")
    resids = ca.resids.tolist()
    resnames = ca.resnames.tolist()
    positions = ca.positions.astype(float)

    centroid, axis = helix_axis(positions)
    angles = residue_angles(positions, centroid, axis)

    three_to_one = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }

    rows = []
    for r, rn, ang in zip(resids, resnames, angles):
        aa = three_to_one.get(rn, "X")
        rows.append(
            {
                "resid": r,
                "resname": rn,
                "aa": aa,
                "angle_deg": round(ang, 1),
                "is_polar": aa in POLAR,
                "is_interface": r in interface_residues,
            }
        )

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["resid", "resname", "aa", "angle_deg", "is_polar", "is_interface"])
        w.writeheader()
        w.writerows(rows)

    polar_angles = [row["angle_deg"] for row in rows if row["is_polar"]]
    interface_angles = [row["angle_deg"] for row in rows if row["is_interface"]]

    polar_mean, polar_R = circular_mean_R(polar_angles) if polar_angles else (float("nan"), float("nan"))
    interface_mean, interface_R = circular_mean_R(interface_angles) if interface_angles else (float("nan"), float("nan"))
    diff = angular_diff(polar_mean, interface_mean) if polar_angles and interface_angles else float("nan")

    print(f"{args.pdb}")
    print(f"  polar/charged residues (n={len(polar_angles)}): {[r['resid'] for r in rows if r['is_polar']]}")
    print(f"  polar patch: mean direction={polar_mean:.1f} deg, clustering R={polar_R:.3f} (0=spread, 1=tight)")
    print(f"  interface patch: mean direction={interface_mean:.1f} deg, clustering R={interface_R:.3f}")
    print(f"  angular separation between polar patch and interface face: {diff:.1f} deg (0=same face, 180=opposite face)")


if __name__ == "__main__":
    main()
