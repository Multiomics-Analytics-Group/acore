from importlib.metadata import version

import dsp_pandas  # sets up pandas formatting options

from . import (
    batch_correction,
    correlation_analysis,
    decomposition,
    differential_regulation,
    drift_correction,
    enrichment_analysis,
    exploratory_analysis,
    filter_metabolomics,
    imputation_analysis,
    io,
    multiple_testing,
    normalization,
    permutation_test,
    types,
    utils,
)

__all__ = [
    "batch_correction",
    "correlation_analysis",
    "decomposition",
    "differential_regulation",
    "drift_correction",
    "dsp_pandas",
    "enrichment_analysis",
    "exploratory_analysis",
    "filter_metabolomics",
    "imputation_analysis",
    "io",
    "multiple_testing",
    "normalization",
    "permutation_test",
    "types",
    "utils",
]
__version__ = version("acore")
