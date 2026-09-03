#!/usr/bin/env python3
"""Step 02 — build a CG membrane system with 3 far-apart monomer copies for one (variant, replica).

Pipeline (see plan.md / CLAUDE.md for the rationale behind every number):
  1. Align each martinized monomer's helix axis to the membrane normal z (PCA on its BB beads), then
     flip so N->C points +z consistently across all three copies.
  2. Rotate each copy about z by a replica-specific azimuth (RandomState(seed=rep)) so the three chains
     face independent directions and replicas are genuinely independent, not just relabelled.
  3. Place the three copies at the vertices of an equilateral triangle (edge EDGE_NM), centroid at the
     box centre, spanning the bilayer mid-plane.
  4. Hand the 3-chain assembly to insane, which builds the symmetric bilayer around them (packs lipids,
     carves the protein cavity, removes overlaps), solvates with W and adds 0.15 M NaCl (-charge auto).
  5. Rebuild topol.top with the real MARTINI 3 includes + `PROA_0  3`, in the coordinate order insane
     wrote (protein first).
  6. Assert the three chains' pairwise MINIMUM-IMAGE BB-centroid distances are all >= MIN_IMAGE_OK. This
     is the PBC self-check: with edge < box/2 the real distance is already the min-image one, but we
     verify against the actual box insane produced rather than trusting the intended geometry.

Cardinal constraint upheld structurally, not by inspection: each chain is a separate PROA_0 molecule
with its own intra-chain elastic network (step 01, -eunit molecule) — nothing here couples the chains.

Run with martini_env python (numpy). insane is called as a subprocess.

Usage:  build_system.py --variant T1 --rep 1
"""
import argparse
import subprocess
from pathlib import Path

import numpy as np

GMX_MODULE = "gromacs/2024.2_CUDA12.4"
# minimal mdp: just enough for grompp to emit a tpr that genion can use (no dynamics run)
IONS_MDP = """integrator = steep
nsteps = 0
cutoff-scheme = Verlet
coulombtype = reaction-field
rcoulomb = 1.1
epsilon_r = 15
vdw-type = cutoff
rvdw = 1.1
"""

# ---- geometry / composition (shared across variants; see plan.md "已敲定的方法学决定") ----
BOX_XY_NM = 20.0          # square box in-plane size
BOX_Z_NM = 11.0           # box height (bilayer ~4 nm + ~3.5 nm water each side)
EDGE_NM = 8.0             # equilateral-triangle edge (COM-COM); < BOX_XY/2 so real dist == min image
LIPIDS = [("POPC", 45), ("POPE", 38), ("POPS", 16)]   # symmetric bilayer, matches atomistic 25:21:9
SALT = 0.15              # mol/L NaCl
MIN_IMAGE_OK = 7.5       # nm; hard floor for the min-image self-check

HERE = Path(__file__).resolve().parent
FF = HERE.parent / "00_forcefield"
INSANE = Path.home() / ".conda/envs/martini_env/bin/insane"


def read_pdb_atoms(path):
    """Return (names, resids, coords[A]) for ATOM records, in file order."""
    names, resids, xyz = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            names.append(line[12:16].strip())
            resids.append(int(line[22:26]))
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return names, np.array(resids), np.array(xyz)


def rot_axis_to_z(axis):
    """Rotation matrix sending unit vector `axis` onto +z (Rodrigues)."""
    a = axis / np.linalg.norm(axis)
    z = np.array([0.0, 0.0, 1.0])
    v = np.cross(a, z)
    s = np.linalg.norm(v)
    c = float(np.dot(a, z))
    if s < 1e-8:
        return np.eye(3) if c > 0 else np.diag([1.0, -1.0, -1.0])
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1 - c) / (s * s))


def rot_z(deg):
    t = np.radians(deg)
    ct, st = np.cos(t), np.sin(t)
    return np.array([[ct, -st, 0], [st, ct, 0], [0, 0, 1.0]])


def align_monomer(names, resids, xyz):
    """Center, align helix (PCA on BB) to z, flip so residue-1 BB is at -z. Returns coords[A]."""
    bb = np.array([n == "BB" for n in names])
    P = xyz - xyz[bb].mean(axis=0)
    # principal axis of the backbone = largest-variance direction
    _, _, Vt = np.linalg.svd(P[bb] - P[bb].mean(axis=0))
    P = P @ rot_axis_to_z(Vt[0]).T
    # orient N->C along +z: lowest resid BB should sit at lower z
    bb_res = resids[bb]
    z_by_res = P[bb][:, 2]
    if z_by_res[np.argmin(bb_res)] > z_by_res[np.argmax(bb_res)]:
        P = P @ np.diag([1.0, -1.0, -1.0])   # 180 deg about x
    return P


def triangle_vertices_A():
    """xy of the 3 equilateral-triangle vertices (Angstrom), centroid at box centre."""
    c = BOX_XY_NM * 10 / 2.0
    r = EDGE_NM * 10 / np.sqrt(3.0)            # circumradius
    return [(c + r * np.cos(np.radians(a)), c + r * np.sin(np.radians(a))) for a in (90, 210, 330)]


def min_image_check(centroids_nm, box_nm):
    """Pairwise minimum-image distances between chain centroids; returns list of (i,j,dist)."""
    out = []
    for i in range(3):
        for j in range(i + 1, 3):
            d = centroids_nm[i] - centroids_nm[j]
            d -= box_nm * np.round(d / box_nm)
            out.append((i, j, float(np.linalg.norm(d))))
    return out


def write_pdb(path, chains):
    """chains: list of (names, coords[A]); write 3 chains in order with chain IDs A/B/C."""
    lines, serial = [], 1
    for ci, (names, coords) in enumerate(chains):
        chain_id = "ABC"[ci]
        for k, (nm, xyz) in enumerate(zip(names, coords)):
            lines.append(
                f"ATOM  {serial:5d} {nm:<4s} PRO {chain_id}{(k // 1 % 9999) + 1:4d}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00\n"
            )
            serial += 1
        lines.append("TER\n")
    Path(path).write_text("".join(lines))


def gmx(out_dir, script):
    """Run a gmx command sequence with the GROMACS module loaded; raise on failure."""
    r = subprocess.run(["bash", "-lc", f"module load {GMX_MODULE} && cd {out_dir} && {script}"],
                       capture_output=True, text=True)
    (out_dir / "gmx.log").write_text((out_dir / "gmx.log").read_text() + r.stdout + r.stderr
                                     if (out_dir / "gmx.log").exists() else r.stdout + r.stderr)
    if r.returncode != 0:
        raise SystemExit(f"gmx step failed (see {out_dir/'gmx.log'}):\n{r.stderr[-2000:]}")


def ionize(out_dir):
    """Add 0.15 M NaCl and neutralize with gmx genion, using the true topology charge (protein + PS).

    insane can't read CG protein charge, so it leaves the system non-neutral by the protein's net charge
    (+3/+3/+6/+6 for T1-T4). genion reads topol.top -> PROA_0.itp, so it neutralizes correctly.
    """
    (out_dir / "ions.mdp").write_text(IONS_MDP)
    gmx(out_dir,
        "gmx grompp -f ions.mdp -c system_insane.gro -p topol.top -o ions.tpr -maxwarn 5 && "
        "gmx select -s ions.tpr -on w.ndx -select '\"W\" resname W' && "   # group named exactly W
        "printf 'W\\n' | gmx genion -s ions.tpr -n w.ndx -o system.gro -p topol.top "
        "-pname NA -nname CL -neutral -conc 0.15")


def build_topology(out_dir, variant, rep, insane_top):
    """Write a self-contained topol.top: real MARTINI3 includes + PROA_0 x3 + insane's non-protein mols."""
    mol_lines = []
    in_mols = False
    for line in Path(insane_top).read_text().splitlines():
        s = line.split(";")[0].strip()
        if s.lower().startswith("[") and "molecules" in s.lower():
            in_mols = True
            continue
        if in_mols and s:
            name = s.split()[0]
            if name.lower().startswith("protein"):   # drop insane's protein bookkeeping
                continue
            mol_lines.append(s)
    ff_rel = "../../../00_forcefield"   # topol.top lives in 02_build/T{n}/rep{nn}/
    header = [
        f'#include "{ff_rel}/martini_v3.0.0.itp"',
        f'#include "{ff_rel}/martini_v3.0.0_phospholipids_v1.itp"',
        f'#include "{ff_rel}/martini_v3.0.0_solvents_v1.itp"',
        f'#include "{ff_rel}/martini_v3.0.0_ions_v1.itp"',
        '#include "PROA_0.itp"',
        "",
        "[ system ]",
        f"proCAR {variant} rep{rep:02d} CG self-assembly",
        "",
        "[ molecules ]",
        "PROA_0    3",
    ]
    Path(out_dir, "topol.top").write_text("\n".join(header + mol_lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variant", required=True, choices=["T1", "T2", "T3", "T4"])
    ap.add_argument("--rep", type=int, required=True)
    args = ap.parse_args()

    mono = HERE.parent / "01_martinize" / args.variant / "monomer_cg.pdb"
    itp = HERE.parent / "01_martinize" / args.variant / "PROA_0.itp"
    out = HERE / args.variant / f"rep{args.rep:02d}"
    out.mkdir(parents=True, exist_ok=True)

    names, resids, xyz = read_pdb_atoms(mono)
    aligned = align_monomer(names, resids, xyz)      # centered at origin, axis||z

    rng = np.random.RandomState(args.rep)            # deterministic per replica
    azimuths = rng.uniform(0, 360, size=3)
    verts = triangle_vertices_A()
    zc = BOX_Z_NM * 10 / 2.0

    chains, centroids_nm = [], []
    for ci in range(3):
        c = aligned @ rot_z(azimuths[ci]).T
        c = c + np.array([verts[ci][0], verts[ci][1], zc])
        chains.append((names, c))
        centroids_nm.append(c.mean(axis=0) / 10.0)

    proteins_pdb = out / "proteins.pdb"
    write_pdb(proteins_pdb, chains)

    # --- insane: bilayer + solvent + salt around the 3 chains ---
    insane_gro = out / "system_insane.gro"
    insane_top = out / "topol_insane.top"
    cmd = [str(INSANE), "-f", str(proteins_pdb), "-o", str(insane_gro), "-p", str(insane_top),
           "-x", str(BOX_XY_NM), "-y", str(BOX_XY_NM), "-z", str(BOX_Z_NM), "-pbc", "square",
           "-sol", "W", "-center"]   # salt/neutralization done by genion (insane can't see CG protein charge)
    for name, ab in LIPIDS:
        cmd += ["-l", f"{name}:{ab}"]
    log = subprocess.run(cmd, capture_output=True, text=True)
    (out / "insane.log").write_text(log.stdout + "\n===STDERR===\n" + log.stderr)
    if not insane_gro.exists():
        raise SystemExit(f"insane failed; see {out/'insane.log'}")

    # --- topology + local itp copy, then ionize (0.15 M NaCl + neutralize) ---
    Path(out, "PROA_0.itp").write_text(itp.read_text())
    build_topology(out, args.variant, args.rep, insane_top)
    ionize(out)                               # writes system.gro + updates topol.top
    system_gro = out / "system.gro"

    # --- PBC self-check against the actual box in the final system ---
    box_nm = np.array([float(v) for v in system_gro.read_text().splitlines()[-1].split()[:3]])
    dists = min_image_check(centroids_nm, box_nm)
    print(f"[{args.variant} rep{args.rep:02d}] box(nm)={box_nm}  azimuths={np.round(azimuths,1)}")
    for i, j, d in dists:
        print(f"  chain {i}-{j} min-image centroid dist = {d:.2f} nm")
    bad = [d for *_, d in dists if d < MIN_IMAGE_OK]
    if bad:
        raise SystemExit(f"PBC self-check FAILED: {min(bad):.2f} nm < {MIN_IMAGE_OK} nm floor")
    print(f"  PBC self-check OK (all >= {MIN_IMAGE_OK} nm)")

    # tidy scratch (intermediate gro/tpr/ndx, gmx backups #..#, mdout.mdp, genion temp),
    # keep only what step 03 needs + provenance
    keep = {"system.gro", "topol.top", "PROA_0.itp", "proteins.pdb", "insane.log", "gmx.log"}
    for f in out.iterdir():
        if f.is_file() and f.name not in keep:
            f.unlink()
    print(f"  wrote {system_gro} , topol.top")


if __name__ == "__main__":
    main()
