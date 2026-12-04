---
name: bbmr-run
description: Run Pseudocount-Free Bayesian Beta-Binomial Meta-Regression (bbmr) end-to-end on single-variant case-control WES/WGS summary statistics (TSV, CSV, BGZ, or Parquet), including schema inspection, germline protein-altering coding QC, optional within-gene LD pruning, discrete (AN_case, AN_ctrl) exposure-stratum calibration, overdispersion estimation, exact Laplace Bayesian Model Averaging across M1-M7, and discovery reporting. Use whenever the user wants to analyze rare-variant case-control sequencing summary statistics with the Rivas Lab Beta-Binomial meta-regression framework.
---

# `bbmr-run`: End-to-End Bayesian Beta-Binomial Meta-Regression

Run the Rivas Lab pseudocount-free **Bayesian Beta-Binomial Meta-Regression (`bbmr`)** pipeline on case-control single-variant rare-coding summary statistics.

## Statistical Guardrails (Always Enforce)
1. **Strict $`\log_{10}\mathrm{BF}`$ notation:** Always report evidence explicitly as **`log10 Bayes factor`** (`log10_BF_joint`, `log10_BF_intercept`, `log10_BF_beta_M1_LoF_only`, `log10_BF_beta_M2_AM_only`, `log10_BF_beta_M3_Constraint_only`) — never write bare "Bayes factor" for base-10 log values. Reference scale: `log10_BF >= 2.0` = raw `BF >= 100` (decisive/substantial rare-variant discovery), `>= 3.0` = raw `BF >= 1,000`, `>= 4.0` = raw `BF >= 10,000`.
2. **Zero pseudocounts in the likelihood:** Never add pseudocounts to allele counts (`ac_case`, `ac_ctrl`). `bbmr` evaluates the exact Bernoulli likelihood for every singleton (`m_i = 1`) and the exact Beta-Binomial likelihood for multi-carrier variants (`m_i >= 2`).
3. **Strict germline protein-altering coding universe:** By default, exclude 100% of `synonymous_variant`, intronic `splice_region_variant`, UTR, and intergenic annotations (`strict_coding_only=True`), and audit somatic hypermutation / paralog loci such as `IGLL5` separately rather than letting them enter primary discovery counts.
4. **Never leak or fabricate annotations:** If AlphaMissense (`am_pathogenicity`) or regional constraint (`prob_0`) columns are absent in the user's file, `bbmr` automatically sets the missing covariate column to zero and evaluates the remaining active axes cleanly without failing. Always report annotation coverage explicitly.

## Step-by-Step Execution Procedure

### Step 1: Verify `bbmr` Installation
Check if the `bbmr` CLI is installed in the active Python environment:
```bash
bbmr --version
```
If not installed, install directly from the local repository or GitHub:
```bash
pip install -e ".[all]"
# Or remotely:
pip install "bbmr[all] @ git+https://github.com/marivascruz/betabinom-metaregression.git"
```
If the user wants a fast sanity check before touching real data, run the built-in 5-second synthetic benchmark:
```bash
bbmr demo --out ./bbmr_demo_out --plot
```

### Step 2: Inspect Input Schema & Column Mapping
Before running the full exome scan, always inspect the user's file:
```bash
bbmr inspect --input <USER_FILE> --nrows 50000
```
Required minimum fields (auto-detected across Broad/Hail/RGC/UKB/Regenie/SAIGE aliases, or mapped via `--col-map`):
- Gene symbol or Ensembl ID (`gene_name` / `SYMBOL` / `gene` or `gene_id` / `ENSEMBL`)
- Case & control minor allele counts (`ac_case`, `ac_ctrl`)
- Case & control allele numbers (`an_case`, `an_ctrl`)

Recommended fields (dramatically boost discovery power for missense & truncating architectures):
- `consequence` (Sequence Ontology term such as `missense_variant`, `stop_gained`, `frameshift_variant`, `splice_donor_variant`, `splice_acceptor_variant`)
- `am_pathogenicity` (DeepMind AlphaMissense score in `[0, 1]`)
- `prob_0` (HMM regional evolutionary constraint probability in `[0, 1]`)
- Optional `group` (cohort / ancestry / phenotype stratum — calibrated independently per group!)
- Optional `variant_id` (required if supplying `--ld-pairs` for within-gene LD pruning)
- Optional covariate-adjusted `beta` & `se` (for hybrid Gaussian+Beta-Binomial mode; pass `--pure-betabinom` to force exact Beta-Binomial on all sites)

If any column names do not auto-resolve, pass explicit `--col-map`, e.g.:
```bash
bbmr inspect --input <USER_FILE> --col-map ac_case=Cases_AC ac_ctrl=Controls_AC an_case=Cases_AN an_ctrl=Controls_AN gene_name=SYMBOL
```

### Step 3: Execute Full Pipeline (`bbmr run`)
Run the primary rare-coding discovery scan (`AF <= 0.001`, `min_variants = 25`):
```bash
bbmr run \
  --input <USER_FILE> \
  --out <OUT_DIR> \
  --max-af 0.001 \
  --min-variants 25 \
  --prior-scales 0.25,0.50,1.00 \
  --workers 4 \
  --plot
```
If the user provides a within-gene LD pairs table (`var1`, `var2`, `r` or `r2`), include greedy MAC-ordered pruning:
```bash
  --ld-pairs <LD_PAIRS_FILE> --r-thresh 0.05
```

### Step 4: Validate Calibration & Present Results
Immediately check calibration using `bbmr validate`:
```bash
bbmr validate --results <OUT_DIR>/bbmr_gene_results.tsv
```
Inspect `<OUT_DIR>/bbmr_calibration_summary.json` and `<OUT_DIR>/bbmr_gene_results.tsv`, then present a concise summary to the user containing:
1. **QC & Cohort Calibration:** Curated coding variants & genes tested, discrete `(AN_case, AN_ctrl)` exposure strata count, estimated multi-carrier concentration `phi_cohort` (`rho_cohort = 1 / (phi_cohort + 1)`), Empirical-Bayes null intercept SD `tau0_null_sd`, exome-wide median `log10_BF_joint` (should be `< 0`), and giant-gene audit (`n_variants >= 1,500` surviving `>= 2.0`).
2. **Ranked Discoveries (`log10_BF_joint >= 2.0`):** Markdown table listing `gene_name`, `n_variants`, `n_pLoF`, `log10_BF_joint`, the four atomic axes (`Intercept`, `M1 pLoF`, `M2 AlphaMissense`, `M3 Constraint`), `primary_driver`, `co_drivers`, `risk_direction` (`Risk (+)` vs `Protective (-)`), and `overdisp_triggered`.
3. **Next Recommended Actions:** Suggest running `/bbmr-audit` on top novel or ambiguous genes (especially any with `overdisp_triggered == True` or `Protective (-)` direction) and `/bbmr-validate` for ultra-rare `AF <= 1e-4` sensitivity checks.
