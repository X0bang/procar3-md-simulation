#!/usr/bin/env python3
"""Step 02 (variant T1_v2) — T1 trimer-closure test: pre-formed correct DIMER + one free monomer.

Motivation: in v1, T1 formed a specific dimer (3/3, precision 0.89) but NEVER closed to a trimer.
This tests whether that non-closure is kinetic (the 3rd chain just never docked) or thermodynamic
(the trimer state isn't favourable in MARTINI even starting from a correct dimer).

Setup:
  - Chains A, B placed at their DESIGNED positions (the designed A-B interface) = a correctly assembled
    dimer, kept intact.
  - Chain C placed in its designed orientation but pushed radially AWAY from the dimer to a genuine
    min-image separation (>= ~8 nm from both A and B), i.e. a free monomer aimed at its designed slot.
  - Per replica: small azimuthal jitter (+/-JITTER_DEG) on C + small lateral offset + velocity seeds,
    so the three replicas are independent but all present C to its docking site.
  - Question: does C spontaneously dock onto the dimer and close the trimer?

Min-image self-check: only the C-A and C-B pairs must be >= MIN_IMAGE_OK (C's approach is a true
min-image distance). The A-B pair is the intended dimer (close by design) and is reported, not asserted.

Elastic network stays intra-chain (3x separate PROA_0), never cross-chain — the dimer is held only by
real MARTINI non-bonded forces, so "does it stay / does C join" is a genuine physical question.

Run with martini_env python.  Usage:  build_T1v2.py --rep 1
"""
import argparse
import subprocess
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_system as bs
from build_T3v2 import read_ca_by_chain, kabsch, apply, rot_z_about

VARIANT = "T1_v2"
JITTER_DEG = 15.0
SEP_TARGET_NM = 8.5        # push C until min(C-A, C-B) centroid distance reaches this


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

    names, resids, mono_xyz = bs.read_pdb_atoms(mono)
    bb = np.array([n == "BB" for n in names])
    ca = read_ca_by_chain(trimer)
    if len(ca["A"]) != bb.sum():
        raise SystemExit(f"BB count {bb.sum()} != chain-A CA count {len(ca['A'])}")

    # monomer CG -> designed A frame, then C3 copies to B, C (designed dimer + designed C)
    R_A, t_A = kabsch(mono_xyz[bb], ca["A"])
    mono_A = apply(R_A, t_A, mono_xyz)
    R_AB, t_AB = kabsch(ca["A"], ca["B"])
    R_AC, t_AC = kabsch(ca["A"], ca["C"])
    A, B, C = mono_A, apply(R_AB, t_AB, mono_A), apply(R_AC, t_AC, mono_A)

    # push C away from the dimer along (C - dimer_centroid) in xy until min(C-A,C-B) >= SEP_TARGET
    def cent(x):
        return x.mean(0)
    dimer_ctr = (cent(A)[:2] + cent(B)[:2]) / 2
    d = cent(C)[:2] - dimer_ctr
    d = d / np.linalg.norm(d)
    step = 2.0  # A
    for _ in range(2000):
        mind = min(np.linalg.norm((cent(C) - cent(A))[:2]),
                   np.linalg.norm((cent(C) - cent(B))[:2])) / 10.0
        if mind >= SEP_TARGET_NM:
            break
        C = C + np.array([d[0] * step, d[1] * step, 0.0])

    # per-replica independence: jitter C orientation + small lateral offset
    rng = np.random.RandomState(2000 + args.rep)
    C = rot_z_about(cent(C), rng.uniform(-JITTER_DEG, JITTER_DEG))(C)
    C = C + np.array([rng.uniform(-5, 5), rng.uniform(-5, 5), 0.0])

    # recentre whole (A,B,C) at box centre
    allc = np.vstack([A, B, C])
    shift = np.array([bs.BOX_XY_NM * 10 / 2 - allc[:, 0].mean(),
                      bs.BOX_XY_NM * 10 / 2 - allc[:, 1].mean(),
                      bs.BOX_Z_NM * 10 / 2 - allc[:, 2].mean()])
    A, B, C = A + shift, B + shift, C + shift

    chains = [(names, A), (names, B), (names, C)]
    cents_nm = [cent(A) / 10.0, cent(B) / 10.0, cent(C) / 10.0]
    bs.write_pdb(out / "proteins.pdb", chains)

    # insane + genion (reuse) — chain order A,B,C so PROA_0 x3 matches
    insane_gro = out / "system_insane.gro"
    insane_top = out / "topol_insane.top"
    cmd = [str(bs.INSANE), "-f", str(out / "proteins.pdb"), "-o", str(insane_gro), "-p", str(insane_top),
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
    dists = {(i, j): d for i, j, d in bs.min_image_check(cents_nm, box_nm)}
    dAB, dAC, dBC = dists[(0, 1)], dists[(0, 2)], dists[(1, 2)]
    print(f"[{VARIANT} rep{args.rep:02d}] box(nm)={box_nm}")
    print(f"  A-B (dimer, kept close) = {dAB:.2f} nm   [not asserted]")
    print(f"  C-A = {dAC:.2f} nm   C-B = {dBC:.2f} nm   [must be >= {bs.MIN_IMAGE_OK}]")
    if min(dAC, dBC) < bs.MIN_IMAGE_OK:
        raise SystemExit(f"PBC self-check FAILED: monomer C only {min(dAC,dBC):.2f} nm from dimer")
    print(f"  PBC self-check OK (C >= {bs.MIN_IMAGE_OK} nm from both dimer chains)")

    keep = {"system.gro", "topol.top", "PROA_0.itp", "proteins.pdb", "insane.log", "gmx.log"}
    for f in out.iterdir():
        if f.is_file() and f.name not in keep:
            f.unlink()
    print(f"  wrote {system_gro} , topol.top")


if __name__ == "__main__":
    main()
