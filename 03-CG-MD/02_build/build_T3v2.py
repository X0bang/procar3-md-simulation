#!/usr/bin/env python3
"""Step 02 (variant T3_v2) — T3 self-assembly **v2**: separated start + orientation ALIGNED to design.

Difference from build_system.py (v1): v1 places the 3 monomer copies with a RANDOM azimuth each. v2
instead orients each copy exactly as the corresponding chain in the DESIGNED C3 trimer
(infile/T3_v2/trimer_static.pdb), then pulls the three chains radially apart to the same 8 nm edge —
so they start far apart (still genuine self-assembly) but each already faces the designed interface.
Question answered: was T3's v1 non-assembly a kinetic/orientation problem (v2 assembles) or thermodynamic
(v2 still doesn't)?

Method:
  1. Bring the reused T3 monomer CG into the designed chain-A frame (Kabsch: monomer BB -> chain-A CA).
  2. Copy it onto chains B, C via the designed C3 operations (Kabsch chainA CA -> chainB/chainC CA).
     -> a CG replica of the designed trimer, each chain in its designed orientation.
  3. Explode radially in the membrane plane (pure xy translation, orientation untouched) until pairwise
     centroid distance == EDGE_NM (8 nm); recentre at box centre.
  4. Per-replica: small independent azimuthal jitter (+/-JITTER_DEG about each chain's own z axis) +
     later velocity seeds, so the 3 replicas are independent but all start near the aligned orientation.
  5. insane bilayer + genion (0.15 M NaCl, neutralize true charge) + min-image self-check. All reused
     from build_system.py. Elastic network stays intra-chain (3x separate PROA_0), never cross-chain.

Run with martini_env python.  Usage:  build_T3v2.py --rep 1
"""
import argparse
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_system as bs   # reuse read_pdb_atoms, write_pdb, gmx, ionize, build_topology, min_image_check, constants

VARIANT = "T3_v2"
JITTER_DEG = 15.0           # per-replica per-chain azimuthal jitter about local z


def read_ca_by_chain(pdb):
    """Return {chain_id: (resid-ordered CA coords [A])} for a multi-chain atomistic PDB."""
    chains = {}
    for line in Path(pdb).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ch = line[21]
            resid = int(line[22:26])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            chains.setdefault(ch, []).append((resid, xyz))
    out = {}
    for ch, rows in chains.items():
        rows.sort(key=lambda r: r[0])
        out[ch] = np.array([r[1] for r in rows])
    return out


def kabsch(P, Q):
    """Rigid transform (R,t) minimizing |R@P + t - Q| for paired point sets P,Q (Nx3)."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    t = Q.mean(0) - R @ P.mean(0)
    return R, t


def apply(R, t, X):
    return (R @ X.T).T + t


def rot_z_about(point, deg):
    """Rotate about a vertical axis through `point` (xy fixed, z axis)."""
    Rz = bs.rot_z(deg)
    return lambda X: (Rz @ (X - point).T).T + point


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rep", type=int, required=True)
    args = ap.parse_args()

    root = bs.HERE.parent
    mono = root / "01_martinize" / VARIANT / "monomer_cg.pdb"
    itp = root / "01_martinize" / VARIANT / "PROA_0.itp"
    trimer = root / "infile" / VARIANT / "trimer_static.pdb"
    out = bs.HERE / VARIANT / f"rep{args.rep:02d}"
    out.mkdir(parents=True, exist_ok=True)

    # --- 1) monomer CG -> designed chain-A frame ---
    names, resids, mono_xyz = bs.read_pdb_atoms(mono)
    bb = np.array([n == "BB" for n in names])
    ca = read_ca_by_chain(trimer)
    if not all(k in ca for k in "ABC"):
        raise SystemExit(f"trimer PDB must have chains A,B,C; got {list(ca)}")
    if not (len(ca["A"]) == bb.sum()):
        raise SystemExit(f"BB count {bb.sum()} != chain-A CA count {len(ca['A'])}")
    R_A, t_A = kabsch(mono_xyz[bb], ca["A"])          # BB -> chain A CA
    mono_A = apply(R_A, t_A, mono_xyz)                # whole monomer now in chain-A designed pose

    # --- 2) C3 copies onto chains B, C (designed orientation) ---
    R_AB, t_AB = kabsch(ca["A"], ca["B"])
    R_AC, t_AC = kabsch(ca["A"], ca["C"])
    copies = [mono_A, apply(R_AB, t_AB, mono_A), apply(R_AC, t_AC, mono_A)]

    # --- 3) explode radially in xy to EDGE_NM, recentre at box centre ---
    cents = np.array([c.mean(0) for c in copies])
    center_xy = cents[:, :2].mean(0)
    R_target = bs.EDGE_NM * 10 / np.sqrt(3.0)         # circumradius (A) so pairwise == EDGE_NM
    for i in range(3):
        rad = cents[i, :2] - center_xy
        newrad = rad / np.linalg.norm(rad) * R_target
        copies[i] = copies[i] + np.array([newrad[0] - rad[0], newrad[1] - rad[1], 0.0])
    # recentre assembly at box centre (xy) and box mid-z
    allc = np.vstack(copies)
    shift = np.array([bs.BOX_XY_NM * 10 / 2 - allc[:, 0].mean(),
                      bs.BOX_XY_NM * 10 / 2 - allc[:, 1].mean(),
                      bs.BOX_Z_NM * 10 / 2 - allc[:, 2].mean()])
    copies = [c + shift for c in copies]

    # --- 4) per-replica small azimuthal jitter about each chain's own z axis ---
    rng = np.random.RandomState(1000 + args.rep)      # distinct stream from v1
    jit = rng.uniform(-JITTER_DEG, JITTER_DEG, size=3)
    for i in range(3):
        ctr = copies[i].mean(0)
        copies[i] = rot_z_about(ctr, jit[i])(copies[i])

    chains = [(names, c) for c in copies]
    centroids_nm = [c.mean(0) / 10.0 for _, c in chains]
    proteins_pdb = out / "proteins.pdb"
    bs.write_pdb(proteins_pdb, chains)

    # --- 5) insane + genion + min-image self-check (reuse build_system machinery) ---
    insane_gro = out / "system_insane.gro"
    insane_top = out / "topol_insane.top"
    import subprocess
    cmd = [str(bs.INSANE), "-f", str(proteins_pdb), "-o", str(insane_gro), "-p", str(insane_top),
           "-x", str(bs.BOX_XY_NM), "-y", str(bs.BOX_XY_NM), "-z", str(bs.BOX_Z_NM), "-pbc", "square",
           "-sol", "W", "-center"]
    for name, ab in bs.LIPIDS:
        cmd += ["-l", f"{name}:{ab}"]
    log = subprocess.run(cmd, capture_output=True, text=True)
    (out / "insane.log").write_text(log.stdout + "\n===STDERR===\n" + log.stderr)
    if not insane_gro.exists():
        raise SystemExit(f"insane failed; see {out/'insane.log'}")

    Path(out, "PROA_0.itp").write_text(itp.read_text())
    bs.build_topology(out, VARIANT, args.rep, insane_top)
    bs.ionize(out)
    system_gro = out / "system.gro"

    box_nm = np.array([float(v) for v in system_gro.read_text().splitlines()[-1].split()[:3]])
    dists = bs.min_image_check(centroids_nm, box_nm)
    print(f"[{VARIANT} rep{args.rep:02d}] box(nm)={box_nm}  jitter={np.round(jit,1)}")
    for i, j, d in dists:
        print(f"  chain {i}-{j} min-image centroid dist = {d:.2f} nm")
    bad = [d for *_, d in dists if d < bs.MIN_IMAGE_OK]
    if bad:
        raise SystemExit(f"PBC self-check FAILED: {min(bad):.2f} nm < {bs.MIN_IMAGE_OK} nm floor")
    print(f"  PBC self-check OK (all >= {bs.MIN_IMAGE_OK} nm)")

    keep = {"system.gro", "topol.top", "PROA_0.itp", "proteins.pdb", "insane.log", "gmx.log"}
    for f in out.iterdir():
        if f.is_file() and f.name not in keep:
            f.unlink()
    print(f"  wrote {system_gro} , topol.top")


if __name__ == "__main__":
    main()
