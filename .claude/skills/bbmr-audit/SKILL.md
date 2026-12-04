---
name: bbmr-audit
description: Perform a deep variant-level forensic audit of one or more candidate genes from a Bayesian Beta-Binomial Meta-Regression (bbmr) scan — decomposing the four orthogonal log10 Bayes factor axes (Intercept, pLoF M1, AlphaMissense M2, Constraint M3), inspecting exonic vs. canonical splice carrier counts, diagnosing why discrete burden masks might miss or dilute the signal, checking overdispersion flags, and generating dose-response plots.
---

# `bbmr-audit`: Variant-Level Forensic Auditor for `bbmr` Genes

Use this skill whenever the user wants to understand **why** a gene was discovered (or missed), inspect its variant-level carrier counts across AlphaMissense and pLoF strata, verify risk vs. protective polarity, or diagnose artifactual inflation vs. genuine rare-coding signal.

## Audit Workflow

### Step 1: Inspect the Gene's Four-Axis `log10_BF` Decomposition
Read the gene's row in `<OUT_DIR>/bbmr_gene_results.tsv` and inspect:
- **Omnibus score:** `log10_BF_joint`
- **Four atomic axes:**
  - `log10_BF_intercept` (`alpha_map` ± `alpha_se`) — uniform coding enrichment across all variants
  - `log10_BF_beta_M1_LoF_only` (`beta_m1_lof_map`) — protein-truncating contrast vs. baseline missense
  - `log10_BF_beta_M2_AM_only` (`beta_m2_am_map`) — continuous AlphaMissense pathogenicity gradient
  - `log10_BF_beta_M3_Constraint_only` (`beta_m3_con_map`) — regional evolutionary constraint gradient
- **Multi-axis synergy:** Compare `log10_BF_beta_M5_AM_LoF`, `log10_BF_beta_M7_AM_LoF_Constraint`, and `log10_BF_beta_BMA` against the best single axis to see if truncating and pathogenic missense variants reinforce each other.
- **Overdispersion flag:** Check `phi_gene` and `overdisp_triggered`. If `overdisp_triggered == True`, the adaptive safeguard lowered `phi_gene` below cohort `phi_cohort` due to excess multi-carrier Pearson chi-squared dispersion — examine high-MAC variants carefully for cohort stratification, paralog mapping, or capture artifacts.

### Step 2: Run the Variant-Stratum Forensic Audit CLI
Execute:
```bash
bbmr audit \
  --input <USER_VARIANT_FILE> \
  --gene <GENE_SYMBOL> \
  --max-af 0.001 \
  --out <AUDIT_OUT_DIR> \
  --plot
```
This outputs `<AUDIT_OUT_DIR>/audit_<GENE_SYMBOL>.tsv` and `<AUDIT_OUT_DIR>/dose_response_<GENE_SYMBOL>.png` stratifying the gene across:
1. `AM < 0.34 (Benign Missense)`
2. `AM 0.34-0.56 (Ambiguous)`
3. `AM 0.56-0.85 (Pathogenic)`
4. `AM >= 0.85 (High-Pathogenicity)`
5. `pLoF (Exonic stop/fs)` — `stop_gained` and `frameshift_variant`
6. `pLoF (Canonical splice)` — `splice_acceptor_variant` and `splice_donor_variant`
7. `pLoF (All Combined)`

### Step 3: Diagnose Structural Mechanisms & Artifacts
Interpret the forensic table explicitly across these four failure/rescue patterns:
1. **Continuous AlphaMissense rescue:** Does `descriptive_or` climb monotonically from `AM < 0.34` (~1.0) through `AM 0.56-0.85` to `AM >= 0.85`? If so, hard binary missense thresholds dilute or miss this gradient.
2. **Exonic pLoF vs. Canonical splice dilution:** Compare `pLoF (Exonic stop/fs)` against `pLoF (Canonical splice)`. If canonical splice variants carry elevated control AC (e.g., alternative-exon splice acceptors) while exonic `stop_gained`/`frameshift` sites show strong case enrichment, document the splice-dilution mechanism explicitly.
3. **Singleton vs. high-MAC driver check:** Check `n_singletons` and inspect whether a single high-MAC variant dominates `ac_case` or `ac_ctrl`. Re-verify the gene at `--max-af 0.0001` (ultra-rare sensitivity) if a single higher-frequency variant drives the bulk of counts.
4. **Polarity & biological direction:** Confirm whether `risk_direction` is `Risk (+)` (case-enriched) or `Protective (-)` (control-enriched; verify whether genuine protective LoF or differential control coverage artifact by checking `an_case` vs. `an_ctrl` across strata).

Present a crisp forensic report linking the exact carrier counts (`ac_case:ac_ctrl`), `log10_BF` decomposition, and dose-response plot path.
