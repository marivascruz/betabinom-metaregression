"""
Unit and statistical calibration test suite for bbmr.
"""
from __future__ import annotations

import math
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import expit, gammaln

from bbmr.cli import main as cli_main
from bbmr.demo import generate_synthetic_exome_dataset
from bbmr.engine import (
    BBMRConfig,
    audit_gene_variants,
    fit_betabinom_metaregression,
    fit_gene_laplace,
    hybrid_bb_kernel,
)
from bbmr.qc import curate_coding_variants, greedy_ld_prune, resolve_columns


def test_singleton_exact_bernoulli_equivalence():
    """For m_i = 1, Beta-Binomial likelihood and derivatives must equal exact Bernoulli for all phi > 0."""
    y = np.array([1.0, 0.0, 1.0, 0.0])
    c = 1.0 - y
    off = np.array([-1.2, -1.1, -0.9, -1.3])
    theta = np.array([0.4, -0.3, 0.7, 0.1])
    is_m = np.zeros(4, dtype=bool)
    b_m = np.zeros(4)
    w_m = np.zeros(4)

    ll_bern, g_bern, h_bern = hybrid_bb_kernel(
        y, c, is_m, b_m, w_m, np.ones(4, dtype=bool), np.zeros(4, dtype=bool), off, theta, phi=20.0
    )
    for phi in (2.0, 18.72, 100.0):
        ll_bb, g_bb, h_bb = hybrid_bb_kernel(
            y, c, is_m, b_m, w_m, np.zeros(4, dtype=bool), np.ones(4, dtype=bool), off, theta, phi=phi
        )
        # Beta-Binomial kernel omits -gammaln(1 + phi) + gammaln(phi) = -ln(phi), which is constant in theta
        np.testing.assert_allclose(ll_bb - np.log(phi), ll_bern, atol=1e-10)
        np.testing.assert_allclose(g_bb, g_bern, atol=1e-10)
        np.testing.assert_allclose(h_bb, h_bern, atol=1e-10)


def test_laplace_marginal_likelihood_matches_numerical_quadrature():
    """1D Laplace log-marginal likelihood must closely match exact numerical quadrature."""
    rng = np.random.default_rng(7)
    n = 120
    off = np.full(n, -1.1)
    m = rng.integers(1, 8, size=n).astype(np.float64)
    y = rng.binomial(m.astype(int), expit(off + 0.35)).astype(np.float64)
    c = m - y
    phi = 25.0
    prior_sd = 0.50

    is_m = np.zeros(n, dtype=bool)
    b_m = np.zeros(n)
    w_m = np.zeros(n)
    m1 = m == 1.0
    ge2 = m >= 2.0
    X = np.ones((n, 1))

    lm_lap, th_map, _ = fit_gene_laplace(y, c, is_m, b_m, w_m, m1, ge2, off, X, np.array([prior_sd]), phi)

    # Exact 1D Gaussian prior integral via quadrature
    def log_integrand(th: float) -> float:
        ll, _, _ = hybrid_bb_kernel(y, c, is_m, b_m, w_m, m1, ge2, off, np.full(n, th), phi)
        return float(np.sum(ll)) - 0.5 * (th / prior_sd) ** 2 - 0.5 * math.log(2.0 * math.pi * prior_sd ** 2)

    peak = log_integrand(float(th_map[0]))
    val, _ = quad(lambda t: math.exp(log_integrand(t) - peak), -5.0, 5.0, epsabs=1e-9, epsrel=1e-9)
    lm_exact = peak + math.log(val)
    assert abs(lm_lap - lm_exact) < 0.02


def test_qc_excludes_synonymous_splice_region_and_igll5():
    """Strict coding curation must exclude synonymous, splice_region, AF > max_af, and IGLL5."""
    df = pd.DataFrame(
        {
            "SYMBOL": ["ATP2A2", "ATP2A2", "ATP2A2", "ATP2A2", "IGLL5"],
            "Consequence": [
                "missense_variant",
                "synonymous_variant",
                "splice_region_variant",
                "stop_gained",
                "missense_variant",
            ],
            "AC_case": [2, 5, 4, 3, 10],
            "AC_ctrl": [1, 10, 8, 0, 5],
            "AN_case": [10000, 10000, 10000, 10000, 10000],
            "AN_ctrl": [30000, 30000, 30000, 30000, 30000],
        }
    )
    std_df, _ = resolve_columns(df)
    cur, excl, counts = curate_coding_variants(std_df, max_af=1e-3)
    assert len(cur) == 2
    assert set(cur["consequence"]) == {"missense_variant", "stop_gained"}
    assert len(excl) == 1 and excl.iloc[0]["gene_name"] == "IGLL5"
    assert counts["n_noncoding_or_splice_region_removed"] == 2


def test_mac_ordered_greedy_ld_pruning():
    """MAC-ordered greedy LD pruning retains the higher-MAC variant of a linked pair."""
    df = pd.DataFrame(
        {
            "variant_id": ["v_high", "v_low", "v_indep"],
            "gene_id": ["G1", "G1", "G1"],
            "group": ["ALL", "ALL", "ALL"],
            "ac_case": [5, 1, 2],
            "ac_ctrl": [10, 1, 2],
        }
    )
    adj = {"v_high": {"v_low"}, "v_low": {"v_high"}}
    pruned, n_rem = greedy_ld_prune(df, adj)
    assert n_rem == 1
    assert set(pruned["variant_id"]) == {"v_high", "v_indep"}


def test_synthetic_exome_calibration_and_signal_recovery():
    """
    End-to-end statistical test on synthetic multi-cohort exome:
      - Null median log10_BF_joint < 0
      - 0/10 giant coding genes (n >= 1,500) produce false positives (>= 2.0)
      - Adaptive safeguard triggers on GENE_OVERDISP_ARTIFACT and keeps it null (< 2.0)
      - All 5 planted true signals recovered at log10_BF_joint >= 2.0 with exact polarity & driver
    """
    df, _ = generate_synthetic_exome_dataset(n_null_genes=120, n_giant_null_genes=8, seed=101)
    res, cal = fit_betabinom_metaregression(df, BBMRConfig(min_variants=25))

    c0 = cal[0]
    assert c0.median_log10_bf_joint < 0.0
    assert c0.n_giant_genes_tested == 8
    assert c0.n_giant_genes_ge_2 == 0
    assert 10.0 < c0.phi_cohort < 45.0

    by_gene = res.set_index("gene_name")
    assert by_gene.loc["GENE_PLOF_RISK", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_PLOF_RISK", "primary_driver"] == "pLoF (M1)"
    assert by_gene.loc["GENE_PLOF_RISK", "risk_direction"] == "Risk (+)"

    assert by_gene.loc["GENE_AM_GRADIENT", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_AM_GRADIENT", "primary_driver"] == "AlphaMissense (M2)"
    assert by_gene.loc["GENE_AM_GRADIENT", "risk_direction"] == "Risk (+)"

    assert by_gene.loc["GENE_CONSTRAINT", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_CONSTRAINT", "primary_driver"] == "Constraint (M3)"

    assert by_gene.loc["GENE_INTERCEPT_RISK", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_INTERCEPT_RISK", "primary_driver"] == "Intercept"

    assert by_gene.loc["GENE_PROTECTIVE_LOF", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_PROTECTIVE_LOF", "risk_direction"] == "Protective (-)"

    assert bool(by_gene.loc["GENE_OVERDISP_ARTIFACT", "overdisp_triggered"]) is True
    assert by_gene.loc["GENE_OVERDISP_ARTIFACT", "log10_BF_joint"] < 2.0

    aud = audit_gene_variants(df, "GENE_AM_GRADIENT")
    assert not aud.empty and "AM >= 0.85 (High-Pathogenicity)" in set(aud["stratum"])


def test_cli_demo_and_validate_smoke(tmp_path):
    """CLI `bbmr demo` + `bbmr validate` + `bbmr audit` run cleanly end-to-end."""
    demo_dir = tmp_path / "demo"
    rc1 = cli_main(["demo", "--out", str(demo_dir), "--seed", "42"])
    assert rc1 == 0
    res_file = demo_dir / "demo_gene_results.tsv"
    assert res_file.exists()

    rc2 = cli_main(["validate", "--results", str(res_file)])
    assert rc2 == 0

    rc3 = cli_main([
        "audit",
        "--input",
        str(demo_dir / "synthetic_exome_variants.tsv.gz"),
        "--gene",
        "GENE_AM_GRADIENT",
        "--out",
        str(tmp_path / "audit"),
    ])
    assert rc3 == 0
    assert (tmp_path / "audit" / "audit_GENE_AM_GRADIENT.tsv").exists()
