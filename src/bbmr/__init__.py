"""
bbmr: Pseudocount-Free Bayesian Beta-Binomial Meta-Regression for Rare-Variant
Exome & Genome Sequencing Summary Statistics.
"""

from .engine import (
    BBMRConfig,
    CalibrationSummary,
    calibrate_cohort,
    fit_betabinom_metaregression,
    fit_gene_laplace,
    hybrid_bb_kernel,
)
from .qc import (
    CANONICAL_CODING_CONSEQUENCES,
    DEFAULT_EXCLUDED_CONSEQUENCES,
    DEFAULT_PLOF_CONSEQUENCES,
    DEFAULT_SHM_EXCLUSION_GENES,
    curate_coding_variants,
    greedy_ld_prune,
    load_variant_table,
    resolve_columns,
)
from .demo import generate_synthetic_exome_dataset

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "BBMRConfig",
    "CalibrationSummary",
    "calibrate_cohort",
    "fit_betabinom_metaregression",
    "fit_gene_laplace",
    "hybrid_bb_kernel",
    "CANONICAL_CODING_CONSEQUENCES",
    "DEFAULT_EXCLUDED_CONSEQUENCES",
    "DEFAULT_PLOF_CONSEQUENCES",
    "DEFAULT_SHM_EXCLUSION_GENES",
    "curate_coding_variants",
    "greedy_ld_prune",
    "load_variant_table",
    "resolve_columns",
    "generate_synthetic_exome_dataset",
]
