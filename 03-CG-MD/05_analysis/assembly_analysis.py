#!/usr/bin/env python3
"""无头批处理:CG 自发组装分析 (headless batch runner for CG self-assembly analysis).

跟 T{n}_assembly_analysis.ipynb 用同一套 lib/cg_assembly.py 判据 (same criterion as the notebooks),
但不画图、不需要 Jupyter —— 适合 cron / 在生产进行中定时刷新表格 (no plotting, cron-friendly, safe to
re-run on an in-progress campaign). 输出与 notebook 一致:
  05_analysis/<V>/data/mindist_<rep>.csv          每重复逐帧 (per-replica per-frame)
  05_analysis/<V>/output/tables/assembly_per_replica.csv
  05_analysis/<V>/output/tables/assembly_summary.csv
  05_analysis/<V>/output/tables/interface_per_residue.csv   (若有组装重复)
  05_analysis/<V>/output/tables/interface_falsification.csv (若有组装重复)

用法 (usage), 在 md_env 环境:
  ~/.conda/envs/md_env/bin/python3 05_analysis/assembly_analysis.py T2
  ~/.conda/envs/md_env/bin/python3 05_analysis/assembly_analysis.py T2 T3 --hold-ns 200 --cutoff 0.65
"""
import argparse
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

CG_ROOT = Path(__file__).resolve().parents[1]          # .../CG-MD
sys.path.insert(0, str(CG_ROOT / "05_analysis" / "lib"))
import cg_assembly as cg                                # noqa: E402

NRES = {"T1": 29, "T2": 30, "T3": 30, "T4": 31}


def run_variant(variant, args):
    prod_root = CG_ROOT / "04_production"
    out_dir = CG_ROOT / "05_analysis" / variant
    data_dir = out_dir / "data"
    tables_dir = out_dir / "output" / "tables"
    for d in (data_dir, tables_dir):
        d.mkdir(parents=True, exist_ok=True)
    static_pdb = CG_ROOT / "infile" / variant / "trimer_static.pdb"

    replicas = cg.discover_replicas(prod_root, variant)
    if not replicas:
        print(f"[{variant}] no prod.xtc found yet under {prod_root/variant}; skip")
        return None
    print(f"[{variant}] replicas: {[r[0] for r in replicas]}")

    results, systems, per_rep = {}, {}, []
    for rep, tpr, xtc in replicas:
        try:
            s = cg.load_cg_system(tpr, xtc, prod_root / variant / rep / "index.ndx")
        except Exception as e:
            print(f"  [{rep}] load failed ({e}); skip")
            continue
        t, d = cg.interchain_bb_mindist(s, step=args.step)
        res = cg.detect_assembly(t, d, cutoff_nm=args.cutoff, hold_ns=args.hold_ns)
        systems[rep], results[rep] = s, res
        pd.DataFrame({
            "time_ns": t, "dist_AB_nm": d[:, 0], "dist_AC_nm": d[:, 1], "dist_BC_nm": d[:, 2],
            "cluster_size": res.cluster_size, "closed_trimer": res.closed_trimer.astype(int),
        }).to_csv(data_dir / f"mindist_{rep}.csv", index=False)
        per_rep.append({
            "replica": rep, "final_state": res.final_state,
            "dimer_fpt_ns": res.dimer_fpt_ns, "trimer_fpt_ns": res.trimer_fpt_ns,
            "frac_dimer": round(res.frac_dimer, 3), "frac_trimer": round(res.frac_trimer, 3),
            "sim_length_ns": round(float(t[-1]), 1),
        })
        print(f"  [{rep}] final={res.final_state} trimer_fpt={res.trimer_fpt_ns} "
              f"frac_trimer={res.frac_trimer:.2f}")

    if not per_rep:
        print(f"[{variant}] no replica loaded; skip")
        return None
    per_rep_df = pd.DataFrame(per_rep)
    per_rep_df.to_csv(tables_dir / "assembly_per_replica.csv", index=False)

    n = len(per_rep_df)
    n_trimer = int((per_rep_df.final_state == "trimer").sum())
    n_any = int(per_rep_df.final_state.isin(["dimer", "trimer"]).sum())
    fpts = per_rep_df.trimer_fpt_ns.dropna()
    variant_summary = {
        "variant": variant, "n_replicas": n,
        "p_assemble_trimer": round(n_trimer / n, 3),
        "p_assemble_any": round(n_any / n, 3),
        "mean_trimer_fpt_ns": round(float(fpts.mean()), 1) if len(fpts) else None,
        "median_trimer_fpt_ns": round(float(fpts.median()), 1) if len(fpts) else None,
        "n_reached_trimer": n_trimer,
    }
    pd.DataFrame([variant_summary]).to_csv(tables_dir / "assembly_summary.csv", index=False)

    # 界面验伪 (interface falsification) —— 只用已组装重复 (assembled replicas only)
    assembled = [rep for rep in results if results[rep].final_state in ("dimer", "trimer")]
    if assembled and static_pdb.exists():
        static = cg.static_interface_residues(static_pdb, cutoff_nm=args.static_cutoff)
        occ_list = []
        for rep in assembled:
            s = systems[rep]
            win = max(1, int(round(args.assembled_window_ns / (s.frame_dt_ns or 0.8))))
            step = max(1, win // 800)
            occ = cg.per_residue_interface_occupancy(
                s, window_frames=win, cutoff_nm=args.interface_cutoff, step=step)
            occ_list.append(occ["occ_mean"])
        cg_occ_mean = np.mean(occ_list, axis=0)
        resids = static["resids"]
        fals = cg.falsify_interface(cg_occ_mean, resids, static["in_contact"],
                                    occ_threshold=args.occ_threshold)
        pd.DataFrame({
            "resid": resids, "resname": static["resnames"],
            "cg_occupancy": np.round(cg_occ_mean, 3),
            "designed_interface": static["in_contact"].astype(int),
            "static_mean_min_dist_nm": np.round(static["mean_min_dist_nm"], 3),
        }).to_csv(tables_dir / "interface_per_residue.csv", index=False)
        pd.DataFrame([{
            "variant": variant, "n_assembled_reps": len(assembled),
            "n_designed": fals["n_static"], "n_cg_interface": fals["n_cg"],
            "recovery": round(fals["recovery"], 3), "precision": round(fals["precision"], 3),
            "jaccard": round(fals["jaccard"], 3),
        }]).to_csv(tables_dir / "interface_falsification.csv", index=False)
        print(f"[{variant}] interface recovery={fals['recovery']:.2f} jaccard={fals['jaccard']:.2f}")

    print(f"[{variant}] summary: {variant_summary}")
    return variant_summary


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("variants", nargs="+", help="e.g. T2 T3")
    ap.add_argument("--cutoff", type=float, default=0.65, help="BB-BB contact cutoff, nm")
    ap.add_argument("--hold-ns", type=float, default=200.0, help="sustained-contact hold time, ns")
    ap.add_argument("--interface-cutoff", type=float, default=0.60, help="per-residue interface cutoff, nm")
    ap.add_argument("--occ-threshold", type=float, default=0.50, help="occupancy => CG-interface residue")
    ap.add_argument("--assembled-window-ns", type=float, default=2000.0, help="trailing window for interface")
    ap.add_argument("--static-cutoff", type=float, default=0.45, help="designed-interface heavy-atom cutoff, nm")
    ap.add_argument("--step", type=int, default=None, help="frame stride (None = every frame)")
    args = ap.parse_args()

    collected = []
    for v in args.variants:
        s = run_variant(v, args)
        if s:
            collected.append(s)

    # 跨变体汇总 (cross-variant roll-up) -> summary/
    if collected:
        summary_dir = CG_ROOT / "05_analysis" / "summary"
        summary_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(collected).to_csv(summary_dir / "cross_variant_assembly.csv", index=False)
        print(f"cross-variant summary -> {summary_dir/'cross_variant_assembly.csv'}")


if __name__ == "__main__":
    main()
