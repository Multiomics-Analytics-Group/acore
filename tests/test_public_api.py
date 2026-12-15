import acore


# acore.__all__ lists the analysis modules a crawl of the public API follows
def test_the_permutation_test_and_drift_correction_modules_are_listed_in_acore():
    # Given the acore package
    # When its public modules are read from __all__
    public_modules = acore.__all__

    # Then both modules are among them
    assert "permutation_test" in public_modules
    assert "drift_correction" in public_modules


def test_the_correlation_and_differential_regulation_modules_are_listed_in_acore():
    # Given the acore package
    # When its public modules are read from __all__
    public_modules = acore.__all__

    # Then both modules are among them
    assert "correlation_analysis" in public_modules
    assert "differential_regulation" in public_modules


def test_the_enrichment_analysis_module_lists_every_enrichment_function():
    # Given the enrichment_analysis module
    # When its public names are read from __all__
    public_names = acore.enrichment_analysis.__all__

    # Then the two enrichment functions that were once left out are among them
    assert "run_enrichment" in public_names
    assert "run_regulation_enrichment" in public_names


def test_the_permutation_test_module_lists_only_its_permutation_tests():
    # Given the permutation_test module
    # When its public names are read from __all__
    public_names = acore.permutation_test.__all__

    # Then they are the three permutation tests, not the helpers it imports
    assert sorted(public_names) == [
        "chi2_permutation",
        "indep_permutation",
        "paired_permutation",
    ]


def test_the_differential_regulation_module_lists_run_deseq2():
    # Given the differential_regulation module
    # When its public names are read from __all__
    public_names = acore.differential_regulation.__all__

    # Then the DESeq2 Wald test is among them
    assert "run_deseq2" in public_names


def test_the_deseq2_module_lists_its_count_qc_functions():
    # Given the deseq2 module of differential_regulation
    # When its public names are read from __all__
    public_names = acore.differential_regulation.deseq2.__all__

    # Then the size factor, normalization and VST functions are among them
    assert {
        "estimate_size_factors",
        "normalize_counts",
        "variance_stabilizing_transformation",
    } <= set(public_names)
