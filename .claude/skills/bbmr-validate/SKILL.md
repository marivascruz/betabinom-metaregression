---
name: bbmr-validate
description: Validate exome-wide statistical calibration, giant-gene length invariance, ultra-rare AF <= 1e-4 stability, and prior-scale robustness of a Bayesian Beta-Binomial Meta-Regression (bbmr) run. Use before sharing discovery tables or manuscripts to verify zero length inflation and reproducible discoveries.
---

# `bbmr-validate`: Exome-Wide Calibration & Sensitivity Auditor

Use this skill to verify that a `bbmr` run is rigorously calibrated across the exome and free of gene-length bias, exposure-stratum leakage, or prior-scale fragility before interpreting or sharing discoveries.

## Validation Checklist

### Step 1: Run Automated Calibration Audit
```bash
bbmr validate --results <OUT_DIR>/bbmr_gene_results.tsv
```
Inspect the JSON output against these empirical calibration standards:
- **`median_log10_BF_joint < 0.0`** (typically `-0.40` to `-1.10` across well-calibrated exomes; positive median indicates unmodeled global stratification or missing exposure strata).
- **`p95_log10_BF_joint < 0.50`** (ensures bulk null genes sit firmly below discovery thresholds).
- **Giant coding-gene null invariance (`n_variants >= 1,500`):** Verify that giant negative-control genes (e.g., `TTN`, `MUC16`, `SYNE1`, `SYNE2`, `NEB`, `DST`, `USH2A`, `OBSCN`, `RYR1`, `RYR2`, `PCLO`, `DNAH5`, `DNAH11`) collapse cleanly below `log10_BF_joint = 2.0` (ideally `< 0.0`). If >2% of giant genes exceed `2.0`, check whether:
  1. Synonymous or `splice_region_variant` rows leaked into the input (ensure `--allow-noncoding` was NOT used);
  2. Correlated rare variants on shared haplotypes were not LD-pruned (supply `--ld-pairs` at `--r-thresh 0.05`);
  3. Multiple ancestries or sequencing platforms were pooled without a `group` column (pass separate `group` labels so each cohort gets independent `(AN_case, AN_ctrl)` exposure strata and `phi_cohort`).

### Step 2: Check Somatic Hypermutation / Paralog Exclusions
Inspect `<OUT_DIR>/bbmr_excluded_shm_audit.tsv` (if present) and verify `IGLL5` or other high-identity paralogs were excluded from primary discovery counts and audited separately.

### Step 3: Run Sensitivity Scans (Recommended for Publication / Target Prioritization)
1. **Ultra-rare sensitivity (`AF <= 1e-4`):**
   ```bash
   bbmr run --input <USER_FILE> --out <OUT_DIR>_af1e4 --max-af 0.0001 --min-variants 25 --workers 4
   ```
   Confirm primary discoveries retain strong support when restricting to ultra-rare alleles (`AF <= 1e-4`) where population stratification is minimal.
2. **Tighter prior-scale sensitivity (`{0.15, 0.35, 0.70}`):**
   ```bash
   bbmr run --input <USER_FILE> --out <OUT_DIR>_tightprior --prior-scales 0.15,0.35,0.70 --workers 4
   ```
   Verify top gene rankings are stable under narrower effect-size priors.

### Step 4: Report Clear Pass/Warning Verdict
Summarize:
- Pass/Warning status from `bbmr validate`
- Calibration parameters (`phi_cohort`, `rho_cohort`, `tau0_null_sd`, `n_an_strata`)
- Giant-gene audit counts and top negative-control `log10_BF_joint` values
- Overlap and stability of top discoveries across primary (`AF <= 1e-3`) and ultra-rare (`AF <= 1e-4`) runs
