"""
Publication-grade diagnostic and discovery plots for bbmr (optional matplotlib dependency).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd


def _require_matplotlib():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except ImportError as exc:
        raise ImportError(
            "matplotlib is required for plotting. Install with: pip install 'bbmr[plot]'"
        ) from exc


def plot_exome_scan_and_calibration(
    results_df: pd.DataFrame,
    out_path: str | Path,
    bf_threshold: float = 2.0,
    title: str = "Bayesian Beta-Binomial Meta-Regression Scan & Null Calibration",
) -> Path:
    """Two-panel summary: (A) ranked log10_BF_joint scan and (B) gene-size null calibration."""
    plt = _require_matplotlib()
    df = results_df.copy()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), facecolor="#ffffff")
    fig.suptitle(title, fontsize=13.0, fontweight="bold", color="#0f172a", y=0.98)

    # Panel A: Ranked genes by log10_BF_joint
    df_s = df.sort_values("log10_BF_joint", ascending=False).reset_index(drop=True)
    x = np.arange(1, len(df_s) + 1)
    y = df_s["log10_BF_joint"].to_numpy(np.float64)
    is_hit = y >= bf_threshold
    is_risk = df_s.get("risk_direction", pd.Series("Risk (+)", index=df_s.index)) == "Risk (+)"

    ax1.scatter(x[~is_hit], y[~is_hit], s=14, color="#94a3b8", alpha=0.65, label="Null genes")
    ax1.scatter(
        x[is_hit & is_risk],
        y[is_hit & is_risk],
        s=36,
        color="#0284c7",
        edgecolor="#0f172a",
        lw=0.6,
        zorder=4,
        label=f"Risk (+) ≥ {bf_threshold:.1f}",
    )
    ax1.scatter(
        x[is_hit & (~is_risk)],
        y[is_hit & (~is_risk)],
        s=36,
        color="#059669",
        edgecolor="#0f172a",
        lw=0.6,
        zorder=4,
        label=f"Protective (−) ≥ {bf_threshold:.1f}",
    )
    ax1.axhline(bf_threshold, color="#dc2626", ls="--", lw=1.1, label=f"Threshold ({bf_threshold:.1f})")
    ax1.axhline(0.0, color="#334155", ls=":", lw=0.8)

    for idx in range(min(10, int(is_hit.sum()))):
        r = df_s.iloc[idx]
        ax1.annotate(
            str(r["gene_name"]),
            (x[idx], y[idx]),
            xytext=(6, 2),
            textcoords="offset points",
            fontsize=7.6,
            fontweight="bold",
            color="#0f172a",
        )

    ax1.set_xscale("log")
    ax1.set_xlabel("Gene Rank (log scale)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("Omnibus log10 BF_joint", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. Exome-Wide Discovery Rank Plot", fontsize=10.5, fontweight="bold")
    ax1.grid(alpha=0.22)
    ax1.legend(fontsize=8.0, frameon=True, loc="upper right")

    # Panel B: Length-invariance calibration (n_variants vs log10_BF_joint)
    nv = df["n_variants"].to_numpy(np.float64)
    bv = df["log10_BF_joint"].to_numpy(np.float64)
    giant = nv >= 1500
    ax2.scatter(nv[~giant], bv[~giant], s=14, color="#64748b", alpha=0.55, label="Standard genes")
    if np.any(giant):
        ax2.scatter(
            nv[giant],
            bv[giant],
            s=30,
            color="#d97706",
            edgecolor="#0f172a",
            lw=0.5,
            zorder=4,
            label=f"Giant genes (n ≥ 1,500; {int((bv[giant] >= bf_threshold).sum())}/{int(giant.sum())} ≥ {bf_threshold:.1f})",
        )
    ax2.axhline(bf_threshold, color="#dc2626", ls="--", lw=1.1)
    ax2.axhline(float(np.median(bv)), color="#0284c7", ls="-.", lw=1.1, label=f"Median = {np.median(bv):.3f}")
    ax2.axhline(0.0, color="#334155", ls=":", lw=0.8)
    ax2.set_xscale("log")
    ax2.set_xlabel("LD-Pruned Coding Variants per Gene (n_g)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Omnibus log10 BF_joint", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. Gene-Length Calibration & Giant-Gene Audit", fontsize=10.5, fontweight="bold")
    ax2.grid(alpha=0.22)
    ax2.legend(fontsize=8.0, frameon=True, loc="upper right")

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out


def plot_four_axis_heatmap(
    results_df: pd.DataFrame,
    out_path: str | Path,
    top_n: int = 20,
    bf_threshold: float = 2.0,
) -> Optional[Path]:
    """Four-axis atomic log10 BF attribution heatmap for top discoveries."""
    plt = _require_matplotlib()
    hits = results_df[results_df["log10_BF_joint"] >= bf_threshold].head(top_n).copy()
    if hits.empty:
        return None

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    cols = [
        "log10_BF_intercept",
        "log10_BF_beta_M1_LoF_only",
        "log10_BF_beta_M2_AM_only",
        "log10_BF_beta_M3_Constraint_only",
        "log10_BF_joint",
    ]
    col_labels = ["Intercept\n(alpha)", "pLoF\n(M1)", "AlphaMissense\n(M2)", "Constraint\n(M3)", "Omnibus\nlog10 BF"]
    mat = hits[cols].to_numpy(np.float64)

    fig, ax = plt.subplots(figsize=(8.8, max(3.6, 0.42 * len(hits) + 1.5)), facecolor="#ffffff")
    vmax = max(4.0, float(np.nanpercentile(mat, 95)))
    im = ax.imshow(mat, cmap="RdYlBu_r", aspect="auto", vmin=-1.5, vmax=vmax)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_c = "#ffffff" if (v > 0.65 * vmax or v < -1.1) else "#0f172a"
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_c)

    ax.set_xticks(np.arange(len(col_labels)))
    ax.set_xticklabels(col_labels, fontsize=8.8, fontweight="bold")
    ax.set_yticks(np.arange(len(hits)))
    ylabels = [
        f"{r.gene_name}  [{'+' if r.risk_direction.startswith('Risk') else '−'}]"
        for r in hits.itertuples()
    ]
    ax.set_yticklabels(ylabels, fontsize=8.5, fontweight="bold")
    ax.set_title("Four-Axis Atomic log10 Bayes Factor Attribution", fontsize=11.0, fontweight="bold", pad=12)
    cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03)
    cbar.set_label("log10 Bayes factor", fontsize=8.5)

    plt.tight_layout()
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out


def plot_gene_dose_response(
    audit_df: pd.DataFrame,
    gene_name: str,
    out_path: str | Path,
) -> Optional[Path]:
    """Plot descriptive variant-stratum odds ratio gradient across AlphaMissense & pLoF bins."""
    plt = _require_matplotlib()
    if audit_df.empty:
        return None
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    sub = audit_df[audit_df["stratum"] != "pLoF (All Combined)"].copy()
    if sub.empty:
        sub = audit_df.copy()

    fig, ax = plt.subplots(figsize=(8.6, 4.4), facecolor="#ffffff")
    y = np.arange(len(sub))
    ors = np.log2(np.clip(sub["descriptive_or"].to_numpy(np.float64), 0.05, 50.0))
    colors = ["#0284c7" if v >= 0 else "#059669" for v in ors]
    ax.barh(y, ors, height=0.58, color=colors, edgecolor="#0f172a", lw=0.7, alpha=0.88)
    ax.axvline(0.0, color="#0f172a", lw=1.0)

    for i, r in enumerate(sub.itertuples()):
        lbl = f"OR={r.descriptive_or:.2f}  ({r.ac_case}:{r.ac_ctrl}, n={r.n_variants})"
        if ors[i] >= 0:
            ax.text(ors[i] + 0.06, i, lbl, va="center", ha="left", fontsize=7.8, color="#1e293b")
        else:
            ax.text(ors[i] - 0.06, i, lbl, va="center", ha="right", fontsize=7.8, color="#1e293b")

    ax.set_yticks(y)
    ax.set_yticklabels(sub["stratum"].tolist(), fontsize=8.4, fontweight="bold")
    ax.invert_yaxis()
    lim = max(2.2, float(np.max(np.abs(ors))) + 2.15)
    ax.set_xlim(-lim, lim)
    ax.set_xlabel("Descriptive log2(Odds Ratio) [Case:Control AC shown]", fontsize=9.2, fontweight="bold")
    ax.set_title(f"{gene_name} — Variant-Level Dose-Response Audit", fontsize=10.8, fontweight="bold")
    ax.grid(axis="x", alpha=0.22)

    plt.tight_layout()
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out
