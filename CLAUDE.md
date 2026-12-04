# CLAUDE.md — Bayesian Beta-Binomial Meta-Regression (`bbmr`)

This repository provides **`bbmr`**, a pip-installable Python library, CLI, and Claude Code Skills plugin implementing the Rivas Lab **Pseudocount-Free Bayesian Beta-Binomial Meta-Regression** framework for rare-variant case-control WES/WGS summary statistics.

## Quick Commands
- Install in editable mode with plotting & test dependencies:
  ```bash
  pip install -e ".[all]"
  ```
- Run the unit & calibration test suite:
  ```bash
  pytest
  ```
- Run the 5-second synthetic exome benchmark (25k cases vs. 75k controls, 10 giant null genes, 5 planted 4-axis signals, 1 overdispersed artifact):
  ```bash
  bbmr demo --out ./bbmr_demo_out --plot
  ```
- Run on a user's single-variant case-control summary statistics file:
  ```bash
  bbmr inspect --input variants.tsv.gz
  bbmr run --input variants.tsv.gz --out ./bbmr_out --workers 4 --plot
  bbmr validate --results ./bbmr_out/bbmr_gene_results.tsv
  bbmr audit --input variants.tsv.gz --gene <GENE> --out ./bbmr_out/audit --plot
  ```

## Bundled Claude Skills
- `bbmr-run` (`skills/bbmr-run/SKILL.md`): End-to-end schema check, germline coding QC, optional LD pruning, calibration, and Beta-Binomial Laplace BMA.
- `bbmr-audit` (`skills/bbmr-audit/SKILL.md`): Variant-level forensic auditing across AlphaMissense bins and exonic vs. canonical splice pLoFs.
- `bbmr-validate` (`skills/bbmr-validate/SKILL.md`): Exome-wide null calibration, giant-gene length invariance, and ultra-rare/prior sensitivity checks.

## Non-Negotiable Scientific Conventions
1. **Strictly report `log10 Bayes factor` (`log10_BF_*`):** Never call a base-10 log Bayes factor a bare "Bayes factor". (`log10_BF >= 2.0` corresponds to raw `BF >= 100`.)
2. **Never add pseudocounts to allele counts** in likelihood fitting (`m_i = 1` reduces identically to exact Bernoulli; `m_i >= 2` uses exact Beta-Binomial with digamma/trigamma analytical derivatives).
3. **Exclude synonymous & intronic `splice_region_variant` rows** during primary coding discovery, and audit somatic hypermutation paralogs (`IGLL5`) separately.
4. **Always inspect calibration (`median_log10_BF_joint < 0` and giant-gene survival rate)** before interpreting novel hits.

## Code Layout
- `src/bbmr/engine.py`: Exact Beta-Binomial Laplace solver, discrete `(AN_case, AN_ctrl)` ridge exposure strata, `phi_c`, `tau0`, adaptive `phi_g` safeguard, `M1`-`M7` BMA, 4-axis attribution.
- `src/bbmr/qc.py`: Flexible loader (TSV/CSV/BGZ/Parquet), alias auto-mapper, strict protein-altering coding filter, MAC-ordered greedy within-gene LD pruning.
- `src/bbmr/plots.py`: Exome discovery & giant-gene calibration plot, 4-axis attribution heatmap, gene dose-response plot.
- `src/bbmr/demo.py`: Reproducible synthetic multi-cohort exome generator.
- `src/bbmr/cli.py`: `bbmr` CLI entrypoint (`inspect`, `run`, `audit`, `validate`, `demo`).
- `tests/test_bbmr.py`: Mathematical, numerical quadrature, QC, calibration, and CLI tests.
