# Extending Trimer Structures with Ideal Alpha-Helix Flanking Residues

**Date**: 2026-07-06  
**Purpose**: All four proCAR TMD trimers were built from computational design models
covering only the core 24 residues. Matt's full sequences require 29–31 residues,
with 3-aa flanking regions on each end modelled as continuous ideal alpha-helices.

---

## Background

The design model PDB files contain only the core TMD region. Matt's instruction:

> "Keep the sequences exactly as they are listed in my email, and model the 'new'
> amino acids as continuous ideal alpha helices."

Each design model represents residues at positions 4–26 or 4–27 of the full target
sequence. The flanking residues (N-terminal 1–3, C-terminal 27/28 onward) had to be
added.

---

## Input Files

All located in `Structure/renamed_for_MD/cleaned/`:

| File | Source | Residues/chain | Notes |
|------|--------|---------------|-------|
| `Trimer1_designmodel.pdb` | `Structure_update/Trimer 1_C3_Model.pse` → object `TRIMER_1_C3` | 24 (res 1–24) | res 1 = Pro cap (unused); core = res 2–24 |
| `Trimer2_C3_5_2.pdb` | `Structure_update/Top Ranked Models.pse` → object `C3_5_2` | 24 (res 1–24) | res 1 = Thr (design artefact, renamed to Val) |
| `Trimer3_C3_2_1.pdb` | CHARMM-GUI input (previously prepared) | 24 (res 1–24) | res 1 = Pro cap (unused); core = res 2–24 |
| `Trimer4_C3_4_2.pdb` | CHARMM-GUI input (previously prepared) | 24 (res 1–24) | res 1–24 = full core |

**Important**: All four PDB files use sequential cross-chain residue numbering —
chain A: res 1–24, chain B: res 25–48, chain C: res 49–72.

---

## Target Sequences (from Matt's email)

| Trimer | Full sequence | Length |
|--------|--------------|--------|
| T1 | `AADLLFILVAILGGLFGAIVAFLLALKRG` | 29 aa |
| T2 | `AADVALLVAFVAYYTALIALIFAILATKRG` | 30 aa |
| T3 | `PLVLLLVLTLLVIFILYAIFGFTAWVVKRG` | 30 aa |
| T4 | `PLVFLFILFLVAGLAYLFTVLLLILLLVKRG` | 31 aa |

---

## Residue Mapping

For each trimer, the existing design model core maps onto a sub-range of the target
sequence. Residues outside that range are modelled from the ideal helix.

| Trimer | Existing residues used | → Target positions | Flanking added (ideal helix) |
|--------|----------------------|-------------------|------------------------------|
| T1 | res 2–24 (23 aa) | pos 4–26 | pos 1–3 (AAD) + pos 27–29 (KRG) |
| T2 | res 1–24 (24 aa) | pos 4–27 | pos 1–3 (AAD) + pos 28–30 (KRG) |
| T3 | res 2–24 (23 aa) | pos 4–26 | pos 1–3 (PLV) + pos 27–30 (VKRG) |
| T4 | res 1–24 (24 aa) | pos 4–27 | pos 1–3 (PLV) + pos 28–31 (VKRG) |

**T2 special case**: existing res 1 is THR (artefact from computational design);
renamed to VAL (the correct design residue). THR-specific side-chain atoms OG1 and
CG2 are dropped; remaining backbone + CB atoms are relabelled as VAL.

---

## Method

### Step 1 — Build ideal alpha-helix template

For each chain of each trimer, PyMOL's `fab` command builds an ideal alpha-helix
(φ = −57°, ψ = −47°) of the full target sequence:

```python
cmd.fab(target_seq, 'ideal', ss=1)
# ss=1 → assign alpha-helix secondary structure
# fab produces a single chain (chain A), residues 1..N
```

### Step 2 — Align ideal helix onto design model

The core CA atoms of the ideal helix are superimposed onto the corresponding CA atoms
of the existing design model chain:

```python
cmd.align(
    'ideal and resi {tgt_s}-{tgt_e} and name CA',      # e.g. resi 4-26
    'existing and chain {ch} and resi {abs_ex_s}-{abs_ex_e} and name CA'
)
# abs_ex_s/e = ex_s/e + chain_offset (accounts for sequential numbering)
```

After alignment, the ideal helix is oriented identically to the design model.

### Step 3 — Build output residue by residue

For each residue position in the full target sequence:

- **Flanking residues** (pos < tgt_s or pos > tgt_e):  
  Atom coordinates taken from the aligned ideal helix.

- **Core residues** (pos tgt_s to tgt_e):  
  Atom coordinates taken from the original design model at the corresponding
  absolute residue number (`abs_ex = rel_ex + chain_offset`).

Output residues are renumbered 1–N per chain (not sequential across chains).

---

## Script

`Structure/renamed_for_MD/extend_trimers.py`

Run with:
```bash
/Applications/PyMOL.app/Contents/MacOS/PyMOL -cq -r Structure/renamed_for_MD/extend_trimers.py
```

The script requires the PyMOL application (tested with PyMOL bundled Python 3.10).
No additional conda environment needed.

---

## Output Files

Located in `Structure/renamed_for_MD/cleaned/full_structure/` — **use these for
CHARMM-GUI upload**:

| File | Residues/chain | Chains | Total ATOM | Alignment RMSD |
|------|---------------|--------|-----------|----------------|
| `proCAR_T1_C3_full_29aa.pdb` | 29 (1–29) | A/B/C | 630 | 0.68 Å |
| `proCAR_T2_C3_5_2_full_30aa.pdb` | 30 (1–30) | A/B/C | 663 | 0.58 Å |
| `proCAR_T3_C3_2_1_full_30aa.pdb` | 30 (1–30) | A/B/C | 726 | 0.55 Å |
| `proCAR_T4_C3_4_2_full_31aa.pdb` | 31 (1–31) | A/B/C | 747 | 1.00 Å |

RMSD is from the core CA alignment (same value for all three chains per trimer,
as all trimers are C3-symmetric homotrimers).

Each output PDB:
- Residues numbered 1–N independently per chain (not sequential)
- No hydrogen atoms
- No HETATM records
- No alternate conformers

---

## Verification

Sequence check (chain A of each output, CA atoms only):

```
T1: AADLLFILVAILGGLFGAIVAFLLALKRG  ✓
T2: AADVALLVAFVAYYTALIALIFAILATKRG  ✓
T3: PLVLLLVLTLLVIFILYAIFGFTAWVVKRG  ✓
T4: PLVFLFILFLVAGLAYLFTVLLLILLLVKRG ✓
```

All sequences match Matt's reference exactly.
