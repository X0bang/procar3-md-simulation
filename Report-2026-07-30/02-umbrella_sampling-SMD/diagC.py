#!/usr/bin/env python3
"""Route-C diagnosis (zero GPU): does the well-bottom ranking depend on the tail,
and exactly which adjacent-window pairs have zero/weak overlap in the interacting region."""
import numpy as np
from pathlib import Path

ROOT = Path("/vast/projects/callab_procar_boyue/proCAR3_v1/02-umbrella_sampling")
SYS = ["T1", "T2", "T3", "T4"]

def load_xy(fn):
    rows = []
    for line in open(fn):
        if line[0] in "#@": continue
        p = line.split()
        if len(p) >= 2:
            try: rows.append([float(x) for x in p])
            except ValueError: pass
    return np.array(rows)

def centers(T):
    c = []
    for line in open(ROOT/f"03_umbrella_windows/{T}/windows.dat"):
        p = line.split()
        if len(p) >= 2:
            try: c.append(float(p[1]))
            except ValueError: pass
    return np.array(c)

print("="*78)
print("PART 1 — adjacent-window histogram overlap, split interacting vs tail")
print("="*78)
gap_report = {}
for T in SYS:
    H = load_xy(ROOT/f"04_wham/{T}/histo.xvg")
    r = H[:, 0]; cols = H[:, 1:]              # each column = one window histogram
    cen = centers(T)
    # order windows by center
    order = np.argsort(cen)
    cen_s = cen[order]; cols_s = cols[:, order]
    dr = np.median(np.diff(r))
    norm = cols_s / (cols_s.sum(axis=0, keepdims=True) * dr + 1e-30)  # area-normalized
    overlaps = []
    for i in range(cols_s.shape[1]-1):
        ov = np.minimum(norm[:, i], norm[:, i+1]).sum() * dr
        midr = 0.5*(cen_s[i]+cen_s[i+1])
        overlaps.append((cen_s[i], cen_s[i+1], midr, ov))
    gap_report[T] = overlaps
    # interacting region = midpoint < 2.5 nm
    weak_int = [(a,b,ov) for (a,b,m,ov) in overlaps if m < 2.5 and ov < 0.10]
    zero_int = [(a,b,ov) for (a,b,m,ov) in overlaps if m < 2.5 and ov < 0.03]
    weak_tail= [(a,b,ov) for (a,b,m,ov) in overlaps if m >=2.5 and ov < 0.10]
    print(f"\n{T}: {cols_s.shape[1]} windows, mean overlap={np.mean([o[3] for o in overlaps]):.3f}")
    print(f"   interacting-region (<2.5nm) weak(<0.10): {len(weak_int)}   near-zero(<0.03): {len(zero_int)}")
    for a,b,ov in zero_int:
        print(f"      ** ZERO GAP {a:.2f}<->{b:.2f} nm  overlap={ov:.3f}  -> candidate to add window at {0.5*(a+b):.2f}")
    for a,b,ov in weak_int:
        if ov >= 0.03:
            print(f"      -  weak     {a:.2f}<->{b:.2f} nm  overlap={ov:.3f}")
    print(f"   tail (>=2.5nm) weak pairs: {len(weak_tail)}")

print("\n"+"="*78)
print("PART 2 — is the depth RANKING driven by the unconverged tail?")
print("cumulative depth = G(r_cut) - G(min), for several cutoffs")
print("="*78)
cuts = [1.5, 2.0, 2.5, 3.0, None]  # None = full
rows = {}
for T in SYS:
    P = load_xy(ROOT/f"04_wham/{T}/pmf.xvg")
    r = P[:,0]; g = P[:,1]
    gmin = g.min()
    d = {}
    for c in cuts:
        if c is None:
            d["full"] = g.max()-gmin
        else:
            m = r <= c
            d[f"<{c}"] = (g[m].max()-gmin) if m.any() else np.nan
    rows[T] = d
cutkeys = [f"<{c}" for c in cuts if c is not None] + ["full"]
hdr = "sys   " + "  ".join(f"{k:>8}" for k in cutkeys)
print(hdr)
for T in SYS:
    print(f"{T}    " + "  ".join(f"{rows[T][k]:8.1f}" for k in cutkeys) + "  (kJ/mol)")
print("\nRanking (deepest->shallowest) at each cutoff:")
for k in cutkeys:
    rank = sorted(SYS, key=lambda T: rows[T][k], reverse=True)
    print(f"  {k:>6}: {' > '.join(rank)}")
