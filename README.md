<p align="center">
  <img src="docs/bbmr_logo.png" alt="bbmr — Bayesian Beta-Binomial Meta-Regression" width="840" />
</p>

<h1 align="center"><code>bbmr</code>: Pseudocount-Free Bayesian Beta-Binomial Meta-Regression</h1>

<p align="center">
  <strong>Installable Python package, CLI, and native Claude Code Skills plugin</strong> for rare-variant case-control WES &amp; WGS summary statistics — developed by the <strong>Rivas Lab (Stanford University)</strong>.
</p>

<p align="center">
  <a href="https://github.com/marivascruz/betabinom-metaregression/actions/workflows/ci.yml"><img src="https://github.com/marivascruz/betabinom-metaregression/actions/workflows/ci.yml/badge.svg" alt="CI" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT" /></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/python-3.9+-blue.svg" alt="Python 3.9+" /></a>
  <a href=".claude-plugin/marketplace.json"><img src="https://img.shields.io/badge/Claude_Code-Plugin_%26_Skills-7C3AED.svg" alt="Claude Code Plugin" /></a>
</p>

> **Looking for quantitative traits (e.g., height, BMI, biomarkers)?** Use the companion exact closed-form Gaussian package: **[`marivascruz/gaussian-metaregression` (`bgmr`)](https://github.com/marivascruz/gaussian-metaregression)**.

---

## Why Bayesian Beta-Binomial Meta-Regression?

Conventional rare-variant gene-burden portals rely on separate, rigidly thresholded binary variant masks (e.g., hard-cut pLoF and missense bins). That discards continuous protein-structure pathogenicity gradients (such as DeepMind AlphaMissense and regional evolutionary constraint), leaves genes without qualifying missense bins untested, and suffers severe false-positive inflation on giant coding genes when rare singletons are analyzed with pseudocounts or naive asymptotic approximations.

`bbmr` models all rare protein-altering coding variants in a gene jointly through a **pseudocount-free exact Beta-Binomial meta-regression**:

- **Exact singleton Bernoulli equivalence:** Conditional on observed total allele count $`m_i = y_i + c_i \ge 1`$, the Beta-Binomial likelihood reduces *identically* to an exact Bernoulli likelihood whenever $`m_i = 1`$ (zero pseudocounts, zero bias on rare singletons).
- **Multi-cohort coverage calibration:** Neutralizes differential exome capture and case-control missingness across discrete $`(\mathrm{AN}_{\mathrm{case}}, \mathrm{AN}_{\mathrm{ctrl}})`$ exposure strata via Empirical-Bayes ridge Newton updates ($`\kappa = 25`$).
- **Empirical overdispersion control:** Estimates cohort multi-carrier concentration $`\hat{\phi}_c`$ via bounded marginal Beta-Binomial MLE, applies bulk score centering and Empirical-Bayes null intercept variance $`\hat{\tau}_0^2`$, and enforces an adaptive per-gene overdispersion safeguard $`\phi_g < \phi_c`$ whenever a gene's multi-carrier Pearson $`\chi^2`$ exceeds $`1.5\times`$ cohort expectation.
- **Exact Laplace Bayesian Model Averaging & 4-axis attribution:** Evaluates analytical digamma/trigamma Newton–Raphson Laplace marginal likelihoods across all seven non-empty functional slope subsets ($`M_1`$ pLoF, $`M_2`$ AlphaMissense, $`M_3`$ Constraint, $`M_4\text{--}M_7`$ combinations) $`\times`$ prior grid $`\{0.25, 0.50, 1.00\}`$, reporting explicit base-10 log Bayes factors ($`\log_{10}\mathrm{BF}_{\mathrm{joint}}`$ and orthogonal atomic scores).
- **Length-invariant exome calibration:** Demonstrated across BipEx v2 (64,435 bipolar cases / 168,101 controls), IBD, and Epi25 with 0 giant-gene false positives ($`n_g \ge 1{,}500`$; `TTN`, `MUC16`, `SYNE1`, `NEB` all $`< 0`$).

```math
y_i \mid m_i \sim \mathrm{BetaBinomial}\!\left(m_i,\; \mathrm{logit}^{-1}(\eta_{0,s(i)} + \theta_i),\; \phi_c\right), \qquad \theta_i = \alpha_g + \tilde{\mathbf{x}}_i^\top \boldsymbol{\beta}_g
```

```math
\ln p(\mathbf{D}_g \mid M, \boldsymbol{\sigma}) = \mathcal{L}_g(\hat{\boldsymbol{\vartheta}}) - \frac{1}{2}\,\hat{\boldsymbol{\vartheta}}^\top \boldsymbol{\Sigma}_0^{-1}\hat{\boldsymbol{\vartheta}} - \frac{1}{2}\ln\det\!\left(\boldsymbol{\Sigma}_0 \mathbf{H}\right)
```

---

## Quickstart 1: Install as a Claude Code Plugin (Recommended for Claude Users)

Any independent **Claude Code** user can register this GitHub repository as a plugin marketplace and install all three `bbmr` skills directly from Claude Code:

```bash
# Inside Claude Code:
/plugin marketplace add marivascruz/betabinom-metaregression
/plugin install bbmr@betabinom-metaregression
```

Then install the Python runtime once in your terminal:

```bash
pip install "bbmr[all] @ git+https://github.com/marivascruz/betabinom-metaregression.git"
```

Now simply ask Claude in plain English (or invoke `/bbmr-run`, `/bbmr-audit`, `/bbmr-validate`):
- *"Run Bayesian Beta-Binomial meta-regression on `my_exome_sumstats.tsv.gz` and plot the top discoveries and giant-gene calibration."*
- *"Audit `ATP2A2` variant-by-variant across AlphaMissense bins and exonic vs. canonical splice pLoFs."*
- *"Validate the exome-wide calibration of `./bbmr_out/bbmr_gene_results.tsv` and run an ultra-rare `AF <= 1e-4` sensitivity check."*

### Alternative: Clone Locally (Auto-Loads `.claude/skills/` and `CLAUDE.md`)

```bash
git clone https://github.com/marivascruz/betabinom-metaregression.git
cd betabinom-metaregression
pip install -e ".[all]"
claude
```

### Alternative: Claude.ai / Claude Desktop Skill Upload

Run `./scripts/package_claude_skills.sh` to generate standalone `.zip` archives (`dist/skills/bbmr-run.zip`, `bbmr-audit.zip`, `bbmr-validate.zip`) ready to upload under **Settings → Capabilities → Skills**.

---

## Quickstart 2: Standalone Python & CLI (No Claude Required)

### 1. Install
```bash
pip install "bbmr[all] @ git+https://github.com/marivascruz/betabinom-metaregression.git"
```

### 2. Run the 5-Second Synthetic Exome Verification Demo
Generates a realistic imbalanced multi-cohort exome dataset (25,000 cases vs. 75,000 controls across 3 coverage strata, $`\phi = 20`$, 10 giant null genes, 1 overdispersed artifact gene, and 5 planted 4-axis signals), fits `bbmr`, validates calibration, and saves diagnostic plots:

```bash
bbmr demo --out ./bbmr_demo_out --plot
```

![Synthetic exome discovery and giant-gene calibration](docs/demo_scan_and_calibration.png)

![Four-axis atomic log10 Bayes factor attribution](docs/demo_four_axis_heatmap.png)

### 3. Run on Your Own Case-Control Exome Summary Statistics
```bash
# Step A: Inspect columns and annotation coverage
bbmr inspect --input your_variants.tsv.gz

# Step B: Run full QC, exposure-stratum calibration, and Beta-Binomial Laplace BMA
bbmr run \
  --input your_variants.tsv.gz \
  --out ./bbmr_results \
  --max-af 0.001 \
  --min-variants 25 \
  --workers 4 \
  --plot

# Step C: Verify exome-wide null calibration and giant-gene invariance
bbmr validate --results ./bbmr_results/bbmr_gene_results.tsv

# Step D: Variant-level forensic audit for any top gene
bbmr audit \
  --input your_variants.tsv.gz \
  --gene ATP2A2 \
  --out ./bbmr_results/audit \
  --plot
```

### 4. Python API
```python
from bbmr import (
    BBMRConfig,
    curate_coding_variants,
    fit_betabinom_metaregression,
    load_variant_table,
    resolve_columns,
)

raw_df = load_variant_table("your_variants.tsv.gz")
std_df, _ = resolve_columns(raw_df)
cur_df, excl_df, qc = curate_coding_variants(std_df, max_af=1e-3)

results_df, calibration = fit_betabinom_metaregression(
    cur_df, BBMRConfig(min_variants=25, n_workers=4)
)
print(results_df.head(10)[["gene_name", "log10_BF_joint", "primary_driver", "risk_direction"]])
```

---

## Input Format & Supported Column Aliases

`bbmr` reads **TSV, CSV, `.gz`, `.bgz`, and Parquet** files and automatically maps standard column names from Broad/Hail, Regeneron RGC, UK Biobank, REGENIE, and SAIGE (or accepts explicit `--col-map canonical=source` overrides):

| Canonical Column | Required? | Auto-Detected Aliases | Description |
|---|:---:|---|---|
| `gene_name` / `gene_id` | **Yes** | `SYMBOL`, `gene`, `GENE`, `ENSEMBL`, `hgnc_symbol` | Gene symbol and/or Ensembl gene ID |
| `ac_case` | **Yes** | `AC_case`, `case_ac`, `Cases_AC`, `ac_cases`, `y` | Alternate allele count in cases ($`\ge 0`$) |
| `ac_ctrl` | **Yes** | `AC_ctrl`, `ctrl_ac`, `Controls_AC`, `ac_controls`, `c` | Alternate allele count in controls ($`\ge 0`$) |
| `an_case` | **Yes** | `AN_case`, `case_an`, `Cases_AN`, `an_cases` | Total sequenced allele number in cases ($`> 0`$) |
| `an_ctrl` | **Yes** | `AN_ctrl`, `ctrl_an`, `Controls_AN`, `an_controls` | Total sequenced allele number in controls ($`> 0`$) |
| `consequence` | Recommended | `Consequence`, `csq`, `CSQ`, `most_severe_consequence` | Sequence Ontology term (`stop_gained`, `frameshift_variant`, `splice_donor_variant`, `splice_acceptor_variant`, `missense_variant`, etc.) |
| `am_pathogenicity` | Recommended | `AlphaMissense`, `alphamissense`, `am_score`, `AM` | DeepMind AlphaMissense pathogenicity score in $`[0, 1]`$ |
| `prob_0` | Optional | `constraint`, `hmm_constraint`, `regional_constraint` | Regional evolutionary constraint probability in $`[0, 1]`$ |
| `group` | Optional | `cohort`, `ancestry`, `phenotype`, `stratum` | Cohort/ancestry label calibrated independently |
| `variant_id` | Optional | `variantID`, `variant`, `ID`, `SNP` | Variant identifier (used for `--ld-pairs` pruning) |
| `beta`, `se` | Optional | `BETA`, `log_or`, `SE`, `stderr` | Covariate-adjusted log-OR & SE for optional hybrid mode on non-sparse variants (`--pure-betabinom` disables hybrid mode) |

### Optional Within-Gene LD Pruning
Pass any user-supplied variant correlation edge list (`var1`, `var2`, `r` or `r2`) via `--ld-pairs edges.tsv.gz --r-thresh 0.05` to apply MAC-ordered greedy within-gene LD pruning before fitting. No restricted biobank LD matrices are bundled in this repository.

---

## Output Files & Interpreting `log10_BF`

Running `bbmr run --out ./bbmr_results --plot` produces:

- `bbmr_gene_results.tsv`: Per-gene results sorted by `log10_BF_joint`, including:
  - `log10_BF_joint`: Omnibus base-10 log Bayes factor combining intercept, slope-only, and full models ($`\ge 2.0 \equiv \mathrm{BF} \ge 100`$; $`\ge 3.0 \equiv \mathrm{BF} \ge 1{,}000`$; $`\ge 4.0 \equiv \mathrm{BF} \ge 10{,}000`$).
  - `log10_BF_intercept`, `log10_BF_beta_M1_LoF_only`, `log10_BF_beta_M2_AM_only`, `log10_BF_beta_M3_Constraint_only`: Exact four-axis atomic attributions.
  - `log10_BF_beta_M4_*` through `M7_*` and `log10_BF_beta_BMA`: Multi-covariate slope evidence.
  - `primary_driver`, `co_drivers`, `driver_effect_log_or`, `risk_direction` (`Risk (+)` vs `Protective (-)`).
  - `phi_gene`, `overdisp_triggered`: Per-gene adaptive multi-carrier concentration safeguard diagnostics.
- `bbmr_calibration_summary.json`: QC counts, coverage strata count, `phi_cohort`, `tau0_null_sd`, null quantiles, and giant-gene audit.
- `bbmr_excluded_shm_audit.tsv`: Separate calibration audit for excluded somatic hypermutation/paralog genes (default: `IGLL5`).
- `exome_scan_and_calibration.png` & `four_axis_attribution.png`: Publication-ready diagnostic & discovery figures.

---

## Bundled Claude Code Skills

| Skill | Trigger / Purpose |
|---|---|
| **`bbmr-run`** | End-to-end guided analysis: inspects user schema, maps columns, runs strict germline coding QC & Beta-Binomial Laplace BMA, checks calibration, and summarizes discoveries. |
| **`bbmr-audit`** | Variant-level carrier forensics: decomposes 4 orthogonal $`\log_{10}\mathrm{BF}`$ axes, audits exonic vs. canonical splice pLoFs and AlphaMissense dose-response bins, diagnoses discrete-mask blind spots, and plots dose-response gradients. |
| **`bbmr-validate`** | Rigorous calibration audit: verifies negative null median $`\log_{10}\mathrm{BF}_{\mathrm{joint}}`$, giant-gene length invariance ($`n_g \ge 1{,}500`$), SHM paralog separation, and ultra-rare / prior-grid sensitivity. |

---

## Testing & Reproducibility

```bash
pip install -e ".[dev]"
pytest
```

The test suite (`tests/test_bbmr.py`) mathematically verifies:
1. Exact equivalence between Beta-Binomial and Bernoulli likelihoods, gradients, and Hessians on singletons ($`m_i = 1`$) across all $`\phi > 0`$.
2. Agreement of the Laplace log-marginal likelihood against exact numerical quadrature (`scipy.integrate.quad`).
3. Strict QC exclusion of `synonymous_variant`, `splice_region_variant`, and `IGLL5`.
4. MAC-ordered greedy within-gene LD pruning.
5. End-to-end calibration (negative null median, 0 giant-gene false positives, adaptive safeguard triggering on overdispersed artifacts, and exact recovery of all 5 planted 4-axis signals).

---

## Citation & Live Rivas Lab Portals

If you use `bbmr` in your research, please cite:

> Rivas, M. A. *Bayesian Beta-Binomial Meta-Regression Uncovers Calcium-Clearance and Valproate-Complex Risk Genes in Bipolar Disorder.* Preprint (2026).

Interactive discovery portals powered by this framework:
- **Rivas Lab Genomics Hub:** https://marivascruz.github.io/
- **Bipolar Disorder (BipEx v2):** https://marivascruz.github.io/bipex-bayesian-metaregression/
- **IBD & Epilepsy (Epi25):** https://marivascruz.github.io/bayesian-betabinom-metaregression/
- **Standing Height (Gaussian Extension):** https://marivascruz.github.io/height-bayesian-metaregression/
