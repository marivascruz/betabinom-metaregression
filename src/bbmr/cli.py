"""
Command-line interface for bbmr (Bayesian Beta-Binomial Meta-Regression).

Subcommands:
  bbmr inspect   --input FILE                  Inspect columns, schema, and consequence breakdown
  bbmr run       --input FILE --out DIR        Run full QC + calibration + Beta-Binomial BMA scan
  bbmr audit     --input FILE --gene GENE      Variant-level carrier forensics & dose-response plot
  bbmr validate  --results FILE                Exome-wide calibration & giant-gene null audit
  bbmr demo      --out DIR                     Run 5-second synthetic exome benchmark end-to-end
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from . import __version__
from .demo import generate_synthetic_exome_dataset
from .engine import BBMRConfig, audit_gene_variants, fit_betabinom_metaregression
from .plots import (
    plot_exome_scan_and_calibration,
    plot_four_axis_heatmap,
    plot_gene_dose_response,
)
from .qc import (
    curate_coding_variants,
    greedy_ld_prune,
    load_ld_adjacency,
    load_variant_table,
    resolve_columns,
)


def _parse_col_map(items: Optional[List[str]]) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    if not items:
        return mapping
    for item in items:
        if "=" not in item:
            raise ValueError(f"Invalid --col-map entry '{item}'. Expected canonical=source_column.")
        k, v = item.split("=", 1)
        mapping[k.strip()] = v.strip()
    return mapping


def _parse_float_tuple(spec: str) -> tuple:
    vals = tuple(float(x.strip()) for x in spec.split(",") if x.strip())
    if not vals:
        raise ValueError("Prior scales must contain at least one positive float.")
    return vals


def cmd_inspect(args: argparse.Namespace) -> int:
    df = load_variant_table(args.input, nrows=args.nrows)
    print(f"File: {args.input} (sampled {len(df):,} rows, {len(df.columns)} columns)")
    print("Raw columns:", ", ".join(df.columns))
    try:
        std_df, resolved = resolve_columns(df, _parse_col_map(args.col_map))
        print("\nResolved canonical columns:")
        for k, v in resolved.items():
            print(f"  {k:20s} <- {v}")
        print("\nConsequence counts (top 12):")
        print(std_df["consequence"].value_counts(dropna=False).head(12).to_string())
        am_cov = (
            100.0 * std_df["am_pathogenicity"].notna().mean()
            if "am_pathogenicity" in std_df.columns
            else 0.0
        )
        con_cov = (
            100.0 * std_df["prob_0"].notna().mean() if "prob_0" in std_df.columns else 0.0
        )
        print(f"\nAnnotation coverage: AlphaMissense={am_cov:.1f}%, Constraint(prob_0)={con_cov:.1f}%")
    except Exception as exc:
        print(f"\nColumn auto-resolution notice: {exc}")
        print("Use --col-map canonical=source (e.g., --col-map ac_case=Cases_AC ac_ctrl=Controls_AC)")
        return 1
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    t0 = time.time()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[bbmr v{__version__}] Loading variant summary statistics: {args.input}")
    raw_df = load_variant_table(args.input)
    std_df, resolved = resolve_columns(raw_df, _parse_col_map(args.col_map))

    exclude_genes = (
        [g.strip() for g in args.exclude_genes.split(",") if g.strip()]
        if args.exclude_genes is not None
        else None
    )
    cur_df, excl_df, qc_counts = curate_coding_variants(
        std_df,
        max_af=args.max_af,
        min_mac=args.min_mac,
        strict_coding_only=not args.allow_noncoding,
        exclude_genes=exclude_genes,
    )
    print(
        f"  QC curated {qc_counts['n_curated_variants']:,} variants across "
        f"{qc_counts['n_curated_genes']:,} genes "
        f"(removed {qc_counts['n_noncoding_or_splice_region_removed']:,} synonymous/non-coding/splice_region; "
        f"excluded {qc_counts['n_shm_excluded_variants']:,} SHM/paralog audit variants)"
    )

    ld_removed = 0
    if args.ld_pairs:
        print(f"  Applying MAC-ordered greedy within-gene LD pruning (|r| > {args.r_thresh})...")
        vids = set(cur_df["variant_id"].astype(str))
        adj = load_ld_adjacency(args.ld_pairs, r_threshold=args.r_thresh, target_vids=vids)
        cur_df, ld_removed = greedy_ld_prune(cur_df, adj)
        print(f"  LD pruning removed {ld_removed:,} coupled variants; {len(cur_df):,} remain.")

    cfg = BBMRConfig(
        min_variants=args.min_variants,
        prior_scales=_parse_float_tuple(args.prior_scales),
        n_workers=args.workers,
        use_hybrid_gaussian_meta=not args.pure_betabinom,
    )

    print(
        f"  Fitting exact pseudocount-free Beta-Binomial Laplace BMA "
        f"(min_variants={cfg.min_variants}, prior_scales={cfg.prior_scales}, workers={cfg.n_workers})..."
    )
    res_df, cal_summaries = fit_betabinom_metaregression(cur_df, cfg)

    res_path = out_dir / "bbmr_gene_results.tsv"
    res_df.to_csv(res_path, sep="\t", index=False)

    # Audit excluded SHM/paralog genes (e.g. IGLL5) separately if present
    excl_audit = []
    if not excl_df.empty:
        excl_cfg = BBMRConfig(
            min_variants=1,
            prior_scales=cfg.prior_scales,
            n_workers=1,
            use_hybrid_gaussian_meta=cfg.use_hybrid_gaussian_meta,
        )
        excl_res, _ = fit_betabinom_metaregression(excl_df, excl_cfg)
        if not excl_res.empty:
            excl_res.to_csv(out_dir / "bbmr_excluded_shm_audit.tsv", sep="\t", index=False)
            excl_audit = excl_res[["gene_name", "n_variants", "log10_BF_joint"]].to_dict("records")

    summary_payload = {
        "bbmr_version": __version__,
        "input": str(args.input),
        "elapsed_seconds": round(time.time() - t0, 2),
        "resolved_columns": resolved,
        "qc_counts": qc_counts,
        "ld_pruned_removed": int(ld_removed),
        "config": {
            "max_af": args.max_af,
            "min_mac": args.min_mac,
            "min_variants": cfg.min_variants,
            "prior_scales": list(cfg.prior_scales),
            "r_thresh": args.r_thresh if args.ld_pairs else None,
        },
        "calibration": [c.to_dict() for c in cal_summaries],
        "discoveries": {
            "log10_BF_ge_2": int((res_df["log10_BF_joint"] >= 2.0).sum()) if len(res_df) else 0,
            "log10_BF_ge_3": int((res_df["log10_BF_joint"] >= 3.0).sum()) if len(res_df) else 0,
            "log10_BF_ge_4": int((res_df["log10_BF_joint"] >= 4.0).sum()) if len(res_df) else 0,
        },
        "excluded_shm_audit": excl_audit,
    }
    cal_path = out_dir / "bbmr_calibration_summary.json"
    cal_path.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")

    print(f"\nCompleted in {summary_payload['elapsed_seconds']:.2f}s -> {res_path}")
    for c in cal_summaries:
        print(
            f"  Cohort [{c.group}]: genes={c.n_genes_tested:,}, strata={c.n_an_strata}, "
            f"phi_c={c.phi_cohort:.2f}, tau0={c.tau0_null_sd:.4f}, "
            f"median_log10_BF={c.median_log10_bf_joint:.3f}, "
            f"giant>=2.0={c.n_giant_genes_ge_2}/{c.n_giant_genes_tested}"
        )

    if len(res_df):
        hits = res_df[res_df["log10_BF_joint"] >= args.bf_threshold]
        print(f"\nTop discoveries (log10_BF_joint >= {args.bf_threshold:.1f}: {len(hits)} genes):")
        if not hits.empty:
            cols = [
                "gene_name",
                "n_variants",
                "n_pLoF",
                "log10_BF_joint",
                "log10_BF_intercept",
                "log10_BF_beta_M1_LoF_only",
                "log10_BF_beta_M2_AM_only",
                "log10_BF_beta_M3_Constraint_only",
                "primary_driver",
                "risk_direction",
            ]
            print(hits[cols].head(20).to_string(index=False))

    if args.plot and len(res_df):
        p1 = plot_exome_scan_and_calibration(
            res_df, out_dir / "exome_scan_and_calibration.png", bf_threshold=args.bf_threshold
        )
        p2 = plot_four_axis_heatmap(
            res_df, out_dir / "four_axis_attribution.png", bf_threshold=args.bf_threshold
        )
        print(f"\nSaved plots: {p1}" + (f", {p2}" if p2 else ""))

    return 0


def cmd_audit(args: argparse.Namespace) -> int:
    raw_df = load_variant_table(args.input)
    std_df, _ = resolve_columns(raw_df, _parse_col_map(args.col_map))
    cur_df, excl_df, _ = curate_coding_variants(
        std_df, max_af=args.max_af, min_mac=1, strict_coding_only=not args.allow_noncoding
    )
    combined = pd.concat([cur_df, excl_df], ignore_index=True)
    aud = audit_gene_variants(combined, args.gene)
    if aud.empty:
        print(f"No curated coding variants found for gene '{args.gene}'.")
        return 1

    print(f"\n=== Variant-Level Forensic Audit: {args.gene} (AF <= {args.max_af}) ===")
    print(aud.to_string(index=False))

    if args.out:
        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        tsv_p = out_dir / f"audit_{args.gene}.tsv"
        aud.to_csv(tsv_p, sep="\t", index=False)
        print(f"\nSaved audit table: {tsv_p}")
        if args.plot:
            fig_p = plot_gene_dose_response(aud, args.gene, out_dir / f"dose_response_{args.gene}.png")
            if fig_p:
                print(f"Saved dose-response plot: {fig_p}")
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    res_df = load_variant_table(args.results)
    if "log10_BF_joint" not in res_df.columns:
        print("Input results file does not contain 'log10_BF_joint'.")
        return 1

    bf = res_df["log10_BF_joint"].to_numpy(np.float64)
    nv = res_df["n_variants"].to_numpy(np.float64)
    giant = res_df[nv >= 1500]
    med = float(np.median(bf))
    p95 = float(np.quantile(bf, 0.95))
    p99 = float(np.quantile(bf, 0.99))
    n_g_hits = int((giant["log10_BF_joint"] >= 2.0).sum()) if len(giant) else 0
    overdisp_n = (
        int(res_df["overdisp_triggered"].sum()) if "overdisp_triggered" in res_df.columns else 0
    )

    checks = {
        "median_log10_bf_negative": med < 0.0,
        "p95_log10_bf_controlled": p95 < 0.5,
        "giant_gene_false_positive_rate_low": (n_g_hits / max(len(giant), 1)) < 0.02,
    }
    passed = all(checks.values())

    report = {
        "status": "PASS" if passed else "WARNING",
        "n_genes_tested": int(len(res_df)),
        "median_log10_BF_joint": round(med, 4),
        "p95_log10_BF_joint": round(p95, 4),
        "p99_log10_BF_joint": round(p99, 4),
        "n_discoveries_ge_2": int((bf >= 2.0).sum()),
        "n_discoveries_ge_3": int((bf >= 3.0).sum()),
        "n_discoveries_ge_4": int((bf >= 4.0).sum()),
        "n_giant_genes_ge_1500": int(len(giant)),
        "n_giant_genes_ge_2": n_g_hits,
        "n_overdisp_safeguard_triggered": overdisp_n,
        "checks": checks,
    }
    print(json.dumps(report, indent=2))
    return 0 if passed else 2


def cmd_demo(args: argparse.Namespace) -> int:
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[bbmr v{__version__}] Generating synthetic imbalanced exome benchmark (25k cases vs 75k controls)...")
    df, truth = generate_synthetic_exome_dataset(seed=args.seed)
    in_path = out_dir / "synthetic_exome_variants.tsv.gz"
    df.to_csv(in_path, sep="\t", index=False, compression="gzip")
    print(f"  Wrote {len(df):,} synthetic variants across {df['gene_name'].nunique()} genes -> {in_path}")

    cfg = BBMRConfig(min_variants=25, n_workers=args.workers)
    t0 = time.time()
    res_df, cal = fit_betabinom_metaregression(df, cfg)
    elapsed = time.time() - t0

    res_path = out_dir / "demo_gene_results.tsv"
    res_df.to_csv(res_path, sep="\t", index=False)
    (out_dir / "demo_calibration.json").write_text(
        json.dumps([c.to_dict() for c in cal], indent=2), encoding="utf-8"
    )

    c0 = cal[0]
    print(
        f"\nDemo completed in {elapsed:.2f}s:\n"
        f"  Calibration: phi_c={c0.phi_cohort:.2f} (true=20.0), tau0={c0.tau0_null_sd:.4f}, "
        f"median_log10_BF={c0.median_log10_bf_joint:.3f}, "
        f"giant_null>=2.0: {c0.n_giant_genes_ge_2}/{c0.n_giant_genes_tested}"
    )

    hits = res_df[res_df["log10_BF_joint"] >= 2.0]
    cols = [
        "gene_name",
        "n_variants",
        "log10_BF_joint",
        "log10_BF_intercept",
        "log10_BF_beta_M1_LoF_only",
        "log10_BF_beta_M2_AM_only",
        "log10_BF_beta_M3_Constraint_only",
        "primary_driver",
        "risk_direction",
    ]
    print("\nRecovered discoveries (log10_BF_joint >= 2.0):")
    print(hits[cols].to_string(index=False))

    art_row = res_df[res_df["gene_name"] == "GENE_OVERDISP_ARTIFACT"]
    if not art_row.empty:
        r = art_row.iloc[0]
        print(
            f"\nOverdispersion artifact check: GENE_OVERDISP_ARTIFACT -> "
            f"phi_gene={r['phi_gene']:.2f} (triggered={r['overdisp_triggered']}), "
            f"log10_BF_joint={r['log10_BF_joint']:+.3f}"
        )

    print("\nPlanted ground truth:")
    for g, desc in truth.items():
        print(f"  {g:22s}: {desc}")

    if args.plot:
        p1 = plot_exome_scan_and_calibration(res_df, out_dir / "demo_scan_and_calibration.png")
        p2 = plot_four_axis_heatmap(res_df, out_dir / "demo_four_axis_heatmap.png")
        aud = audit_gene_variants(df, "GENE_AM_GRADIENT")
        p3 = plot_gene_dose_response(aud, "GENE_AM_GRADIENT", out_dir / "demo_dose_response_GENE_AM_GRADIENT.png")
        print(f"\nSaved demo plots: {p1}, {p2}, {p3}")

    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="bbmr",
        description="Pseudocount-Free Bayesian Beta-Binomial Meta-Regression (Rivas Lab)",
    )
    p.add_argument("--version", action="version", version=f"bbmr {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    # inspect
    pi = sub.add_parser("inspect", help="Inspect variant table schema and column auto-mapping")
    pi.add_argument("--input", required=True, help="Path to TSV/CSV/Parquet/.gz/.bgz variant table")
    pi.add_argument("--nrows", type=int, default=50000, help="Sample rows to inspect (default: 50000)")
    pi.add_argument("--col-map", nargs="*", help="Explicit column overrides (canonical=source)")
    pi.set_defaults(func=cmd_inspect)

    # run
    pr = sub.add_parser("run", help="Run full QC, calibration, and Beta-Binomial Laplace BMA")
    pr.add_argument("--input", required=True, help="Path to single-variant case-control summary table")
    pr.add_argument("--out", required=True, help="Output directory")
    pr.add_argument("--col-map", nargs="*", help="Explicit column overrides (canonical=source)")
    pr.add_argument("--max-af", type=float, default=1e-3, help="Max pooled AF (default: 0.001)")
    pr.add_argument("--min-mac", type=int, default=1, help="Min total MAC (default: 1)")
    pr.add_argument("--min-variants", type=int, default=25, help="Min variants per gene (default: 25)")
    pr.add_argument("--prior-scales", default="0.25,0.50,1.00", help="Comma-separated prior SD grid")
    pr.add_argument("--ld-pairs", default=None, help="Optional LD pairs file (var1, var2, r)")
    pr.add_argument("--r-thresh", type=float, default=0.05, help="Greedy LD pruning |r| cutoff (default: 0.05)")
    pr.add_argument("--exclude-genes", default=None, help="Comma-separated SHM/paralog genes to audit separately (default: IGLL5)")
    pr.add_argument("--allow-noncoding", action="store_true", help="Disable strict protein-altering coding filter")
    pr.add_argument("--pure-betabinom", action="store_true", help="Force exact Beta-Binomial on all sites even if beta/se present")
    pr.add_argument("--bf-threshold", type=float, default=2.0, help="Discovery display/plot log10 BF threshold (default: 2.0)")
    pr.add_argument("--workers", type=int, default=1, help="Parallel worker processes (default: 1)")
    pr.add_argument("--plot", action="store_true", help="Generate diagnostic & discovery PNG plots")
    pr.set_defaults(func=cmd_run)

    # audit
    pa = sub.add_parser("audit", help="Variant-level forensic carrier breakdown for one gene")
    pa.add_argument("--input", required=True, help="Path to variant summary table")
    pa.add_argument("--gene", required=True, help="Gene symbol (e.g., ATP2A2)")
    pa.add_argument("--col-map", nargs="*", help="Explicit column overrides (canonical=source)")
    pa.add_argument("--max-af", type=float, default=1e-3, help="Max pooled AF (default: 0.001)")
    pa.add_argument("--allow-noncoding", action="store_true")
    pa.add_argument("--out", default=None, help="Optional output directory for audit TSV & plot")
    pa.add_argument("--plot", action="store_true", help="Save dose-response PNG plot (requires --out)")
    pa.set_defaults(func=cmd_audit)

    # validate
    pv = sub.add_parser("validate", help="Audit calibration & giant-gene null behavior of a results table")
    pv.add_argument("--results", required=True, help="Path to bbmr_gene_results.tsv")
    pv.set_defaults(func=cmd_validate)

    # demo
    pd_cmd = sub.add_parser("demo", help="Run built-in synthetic exome benchmark & verification")
    pd_cmd.add_argument("--out", default="./bbmr_demo_out", help="Output directory")
    pd_cmd.add_argument("--seed", type=int, default=42, help="Random seed")
    pd_cmd.add_argument("--workers", type=int, default=1, help="Worker processes")
    pd_cmd.add_argument("--plot", action="store_true", help="Also generate demo plots")
    pd_cmd.set_defaults(func=cmd_demo)

    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
