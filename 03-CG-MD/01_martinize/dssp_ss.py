#!/usr/bin/env python3
"""Assign secondary structure for a designed proCAR TM monomer, for martinize2's -ss flag.

Why this exists: the cluster's DSSP is v4.4.11, but vermouth 0.15's built-in `-dssp` integration
only speaks the DSSP 2.x/3.x command line and errors ("unknown option") against v4. DSSP 4.x also
refuses the CHARMM-GUI protomer PDBs directly (blank chain-ID column, PROA as a col-73 segid ->
"does not match rx for pdb_strand_id"). So we sidestep both: parse the PDB with Biopython, stamp a
real chain ID, write spec-compliant mmCIF (which DSSP 4.x parses happily), run mkdssp, and emit the
one-letter SS string to feed martinize2 via `-ss` (the manual-SS path CLAUDE.md prescribes for these
database-less designed peptides).

Usage:  dssp_ss.py <monomer.pdb> <mkdssp_path> <out_dir>
Prints the SS string to stdout; also writes <out_dir>/{<name>.cif,<name>.dssp,<name>_ss.txt}.
Run with the md_env python (has Biopython): ~/.conda/envs/md_env/bin/python3
"""
import subprocess
import sys
from pathlib import Path

from Bio.PDB import MMCIFIO, PDBParser


def main():
    pdb, mkdssp, out_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)
    name = Path(pdb).parent.name  # T1..T4
    cif = out_dir / f"{name}.cif"
    dssp = out_dir / f"{name}.dssp"

    struct = PDBParser(QUIET=True).get_structure(name, pdb)
    for model in struct:
        for ch in model:
            ch.id = "A"  # DSSP 4.x demands a valid strand id; the protomer PDB leaves col 22 blank
    io = MMCIFIO()
    io.set_structure(struct)
    io.save(str(cif))

    subprocess.run([mkdssp, "--output-format", "dssp", str(cif), str(dssp)], check=True)

    lines = dssp.read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if l.lstrip().startswith("#  RESIDUE"))
    ss = []
    for l in lines[i + 1:]:
        if len(l) < 17 or l[13] == "!":
            continue
        code = l[16]
        # martinize2 accepts full DSSP codes; anything unassigned (' ') -> coil 'C'
        ss.append(code if code in "HGIEBTSC" else "C")
    ss_str = "".join(ss)
    (out_dir / f"{name}_ss.txt").write_text(ss_str)
    print(ss_str)


if __name__ == "__main__":
    main()
