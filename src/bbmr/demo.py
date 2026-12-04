"""
Synthetic exome benchmark generator for verifying bbmr installation,
exact singleton Bernoulli equivalence, giant-gene null calibration,
multi-cohort coverage strata, and four-axis signal recovery.
"""
from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy.special import expit


def _draw_betabinom(
    rng: np.random.Generator,
    m: np.ndarray,
    mu: np.ndarray,
    phi: float,
) -> np.ndarray:
    """Sample y ~ BetaBinomial(m, mu, phi); exact Bernoulli when m == 1."""
    m_int = m.astype(np.int64)
    y = np.empty_like(m_int)
    is_sing = m_int == 1
    if np.any(is_sing):
        y[is_sing] = rng.binomial(1, np.clip(mu[is_sing], 1e-9, 1.0 - 1e-9))
    ge2 = ~is_sing
    if np.any(ge2):
        a = np.clip(phi * mu[ge2], 1e-4, None)
        b = np.clip(phi * (1.0 - mu[ge2]), 1e-4, None)
        p = rng.beta(a, b)
        y[ge2] = rng.binomial(m_int[ge2], np.clip(p, 1e-9, 1.0 - 1e-9))
    return y


def generate_synthetic_exome_dataset(
    n_null_genes: int = 180,
    n_giant_null_genes: int = 10,
    phi_true: float = 20.0,
    seed: int = 42,
) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """
    Generate a realistic imbalanced multi-cohort case-control exome summary dataset
    (25,000 cases vs. 75,000 controls across 3 coverage strata, cohort phi = 20)
    containing:
      - `n_null_genes` standard null genes (60-240 variants each)
      - `n_giant_null_genes` giant coding-gene negative controls (1,600-2,400 variants each,
        named GIANT_TTN_1..K) to verify flat length-invariant calibration
      - 5 planted true signals spanning every axis:
          1. GENE_PLOF_RISK      : strong protein-truncating risk gene (beta_LoF = +1.85)
          2. GENE_AM_GRADIENT    : continuous AlphaMissense missense risk gene (beta_AM = +0.55)
          3. GENE_CONSTRAINT     : regional evolutionary constraint risk gene (beta_Con = +0.55)
          4. GENE_INTERCEPT_RISK : uniform coding burden risk gene (alpha = +0.65)
          5. GENE_PROTECTIVE_LOF : protective control-enriched pLoF gene (beta_LoF = -1.75)
      - 1 overdispersed multi-carrier artifact gene (GENE_OVERDISP_ARTIFACT, phi = 2.0)
        to verify the adaptive per-gene overdispersion safeguard
    """
    rng = np.random.default_rng(seed)

    # Three realistic coverage strata with slight differential capture offsets
    strata_an_case = np.array([48000.0, 50000.0, 42000.0])
    strata_an_ctrl = np.array([150000.0, 146000.0, 120000.0])
    strata_shift = np.array([0.00, 0.06, -0.08])

    planted_truth = {
        "GENE_PLOF_RISK": "pLoF (M1) Risk (+)",
        "GENE_AM_GRADIENT": "AlphaMissense (M2) Risk (+)",
        "GENE_CONSTRAINT": "Constraint (M3) Risk (+)",
        "GENE_INTERCEPT_RISK": "Intercept Risk (+)",
        "GENE_PROTECTIVE_LOF": "pLoF (M1) Protective (-)",
    }

    gene_specs = []
    # 5 planted true hits
    gene_specs.append(("GENE_PLOF_RISK", 220, 0.0, 0.0, 0.0, 1.85, phi_true))
    gene_specs.append(("GENE_AM_GRADIENT", 260, 0.0, 0.0, 0.65, 0.0, phi_true))
    gene_specs.append(("GENE_CONSTRAINT", 280, 0.0, 0.70, 0.0, 0.0, phi_true))
    gene_specs.append(("GENE_INTERCEPT_RISK", 200, 0.65, 0.0, 0.0, 0.0, phi_true))
    gene_specs.append(("GENE_PROTECTIVE_LOF", 340, 0.0, 0.0, 0.0, -2.25, phi_true))
    # 1 overdispersed artifact gene (null mean, extreme multi-carrier dispersion)
    gene_specs.append(("GENE_OVERDISP_ARTIFACT", 180, 0.0, 0.0, 0.0, 0.0, 2.0))

    # Giant null negative controls (n_g >= 1500)
    for k in range(1, n_giant_null_genes + 1):
        n_v = int(rng.integers(1600, 2200))
        gene_specs.append((f"GIANT_NULL_{k:02d}", n_v, 0.0, 0.0, 0.0, 0.0, phi_true))

    # Standard null genes
    for k in range(1, n_null_genes + 1):
        n_v = int(rng.integers(70, 220))
        gene_specs.append((f"NULL_GENE_{k:03d}", n_v, 0.0, 0.0, 0.0, 0.0, phi_true))

    frames = []
    vid_counter = 1
    for gname, n_v, alpha, b_con, b_am, b_lof, phi_g in gene_specs:
        st_idx = rng.choice(3, size=n_v, p=[0.65, 0.25, 0.10])
        an1 = strata_an_case[st_idx]
        an0 = strata_an_ctrl[st_idx]
        eta0 = np.log(an1 / an0) + strata_shift[st_idx]

        # Realistic rare MAC distribution (~55% singletons, heavy tail up to AF <= 0.001)
        is_s = rng.random(n_v) < 0.55
        mac = np.where(is_s, 1, np.clip(rng.zipf(1.8, size=n_v) + 1, 2, 120))
        if gname == "GENE_OVERDISP_ARTIFACT":
            mac = np.clip(rng.integers(8, 50, size=n_v), 8, 50)

        # ~10% pLoF, ~90% missense
        is_plof = rng.random(n_v) < (0.14 if "PLOF" in gname or "PROTECTIVE" in gname else 0.08)
        csq = np.where(
            is_plof,
            rng.choice(["stop_gained", "frameshift_variant", "splice_donor_variant"], size=n_v),
            "missense_variant",
        )
        # AlphaMissense bimodal distribution across [0.02, 0.99]
        mix = rng.random(n_v) < 0.30
        am_p = np.where(mix, rng.beta(5.0, 1.1, size=n_v), rng.beta(1.1, 4.5, size=n_v))
        am_p = np.where(is_plof, np.nan, np.clip(am_p, 0.01, 0.99))

        # Evolutionary constraint probability (realistic bimodal constrained domain vs neutral)
        mix_con = rng.random(n_v) < 0.30
        con_p = np.where(mix_con, rng.beta(5.5, 1.1, size=n_v), rng.beta(1.2, 4.2, size=n_v))
        con_p = np.clip(con_p, 0.01, 0.99)

        x_con = -np.log1p(-np.clip(con_p, 0.01, 0.99))
        x_am = -np.log1p(-np.clip(np.where(np.isnan(am_p), 0.35, am_p), 0.01, 0.99))
        x_lof = is_plof.astype(np.float64)

        # Center slopes around neutral background so planted slope effects are clean
        theta = (
            alpha
            + b_con * (x_con - np.mean(x_con))
            + b_am * (x_am - np.mean(x_am))
            + b_lof * x_lof
        )
        mu = expit(eta0 + theta)
        y = _draw_betabinom(rng, mac, mu, phi_g)
        c = mac - y

        vids = [f"chr1:{100000 + vid_counter + i}:A:G" for i in range(n_v)]
        vid_counter += n_v + 10

        frames.append(
            pd.DataFrame(
                {
                    "variant_id": vids,
                    "gene_id": f"ENSG_{gname}",
                    "gene_name": gname,
                    "consequence": csq,
                    "ac_case": y.astype(np.int64),
                    "ac_ctrl": c.astype(np.int64),
                    "an_case": an1.astype(np.int64),
                    "an_ctrl": an0.astype(np.int64),
                    "am_pathogenicity": np.round(am_p, 4),
                    "prob_0": np.round(con_p, 4),
                }
            )
        )

    df = pd.concat(frames, ignore_index=True)
    return df, planted_truth
