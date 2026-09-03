#!/usr/bin/env python3
"""Soften martinize2's k=1e6 rigid side-chain/ring bonds so the system integrates at 20 fs.

martinize2 (MARTINI 3) emits some rigid ring / side-chain connections as [bonds] with force constant
1e6 kJ/mol/nm^2. Explicitly integrated, such a bond has a ~30 fs vibrational period, so the system is
unstable at dt >= ~10 fs — the root cause of the CG-MD equilibration blow-ups.

Two obvious fixes fail for THIS system:
  * lowering dt to <=8 fs  -> stable but ~2.5x slower, infeasible for the microsecond production plan;
  * moving them into [constraints] -> over-couples LINCS with the backbone constraints and destabilizes
    the backbone even at 5 fs (tested).

So we cap the force constant at CAP. At k=1e5 the period is ~90 fs (20 fs is a safe 0.22x period) and the
ring's thermal fluctuation is sqrt(kT/k) ~ 0.005 nm RMS — the links stay effectively rigid, but now
integrable at the production timestep. The [constraints]/[bonds] sectioning is left untouched, so the
backbone-only constraint set that was stable at <=10 fs is unchanged.
"""
import sys

KSTIFF = 1e6        # martinize2's "rigid" bond marker
CAP = 100000.0      # softened fc: rigid enough (~0.005 nm RMS), stable at 20 fs (~90 fs period)
path = sys.argv[1]

out, n = [], 0
section = None
for line in open(path).read().splitlines():
    s = line.split(";")[0].strip()
    if s.startswith("[") and s.endswith("]"):
        section = s.strip("[] ").strip()
        out.append(line)
        continue
    if section == "bonds" and s and s[0].isdigit():
        f = line.split()
        if len(f) >= 5 and float(f[4]) >= KSTIFF:
            f[4] = f"{CAP:g}"
            out.append(" ".join(f))
            n += 1
            continue
    out.append(line)

open(path, "w").write("\n".join(out) + "\n")
print(f"softened {n} stiff bonds (1e6 -> {CAP:g}) in {path}")
