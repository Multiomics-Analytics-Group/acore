import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from acore.correlation_analysis import (
    run_correlation,
    run_efficient_correlation,
    run_multi_correlation,
)
from acore.differential_regulation import run_anova, run_ttest
from acore.exploratory_analysis.decomposition import run_pca
from acore.exploratory_analysis.missing import (
    extract_number_missing,
    extract_percentage_missing,
)
from acore.imputation_analysis import imputation_half_minimum
from acore.normalization import normalize_data_per_group


@pytest.fixture
def measurements():
    rng = np.random.default_rng(42)
    index = pd.Index([f"sample-{i}" for i in range(12)], name="sample")
    features = pd.DataFrame(rng.normal(size=(12, 4)), index=index, columns=list("abcd"))
    groups = pd.Series([1] * 6 + [2] * 6, index=index, name="condition")
    data = features.assign(age=np.arange(12), condition=groups)
    return data, groups


@pytest.mark.parametrize("analyze", [run_ttest, run_anova])
def test_differential_regulation_aligns_external_numeric_groups(measurements, analyze):
    data, groups = measurements
    expected = analyze(
        data, group="condition", subject=None, drop_cols=["age", "condition"]
    )
    actual = analyze(data, group=groups.iloc[::-1], subject=None, drop_cols=["age"])
    assert set(actual["identifier"]) == set("abcd")
    assert_frame_equal(actual, expected)


def test_pca_excludes_numeric_metadata_and_preserves_input(measurements):
    data, groups = measurements
    original = data.copy()
    (expected, loadings, _), _ = run_pca(
        data, group="condition", drop_cols=["age", "condition"]
    )
    for table in (data, data.drop(columns="condition")):
        (actual, _, _), _ = run_pca(table, group=groups.iloc[::-1], drop_cols=["age"])
        assert_frame_equal(actual, expected)
    assert set(loadings.index) == set("abcd")
    assert_frame_equal(data, original)


def test_pca_rejects_series_with_missing_sample_ids(measurements):
    data, groups = measurements
    with pytest.raises(ValueError, match="group must be a Series indexed by the rows"):
        run_pca(data, group=groups.iloc[:-1], drop_cols=["age", "condition"])


def test_missingness_drops_metadata_without_grouping(measurements):
    data, _ = measurements
    excluded = ["age", "condition"]
    assert extract_number_missing(data, 1, drop_cols=excluded, group=None) == list(
        "abcd"
    )
    assert list(
        extract_percentage_missing(data, 0, drop_cols=excluded, group=None)
    ) == list("abcd")


def test_correlation_excludes_group_and_other_numeric_metadata(measurements):
    data, _ = measurements
    actual = run_correlation(data, group="condition", drop_cols=["age"])
    expected = run_correlation(data[list("abcd")])
    assert_frame_equal(actual, expected)


def test_spearman_accepts_two_features_after_dropping_metadata(measurements):
    data, _ = measurements
    r, p = run_efficient_correlation(
        data, method="spearman", drop_cols=["c", "d", "age", "condition"]
    )
    assert r.shape == p.shape == (2, 2)
    assert r[1, 0] == pytest.approx(data["a"].corr(data["b"], method="spearman"))


def test_multi_correlation_aligns_series_using_join_keys(measurements):
    data, labels = measurements
    index = pd.Index(range(len(data)), name="subject")
    features = data[list("abcd")].set_axis(index)
    results = run_multi_correlation(
        {
            "first": features[["a", "b"]].reset_index(),
            "second": features[["c", "d"]].iloc[::-1].reset_index(),
        },
        on="subject",
        group=labels.set_axis(index).iloc[::-1],
    )
    assert_frame_equal(results, run_correlation(features))


def test_grouped_preprocessing_aligns_metadata_by_sample(measurements):
    data, groups = measurements
    data.loc["sample-1", "a"] = np.nan
    external_groups = groups.iloc[::-1]
    features = data.drop(columns="condition")
    expected = imputation_half_minimum(data, group="condition", drop_cols=["age"])
    actual = imputation_half_minimum(features, group=external_groups, drop_cols=["age"])
    assert_frame_equal(actual, expected)

    expected = normalize_data_per_group(
        data, group="condition", drop_cols=["age", "condition"]
    )
    actual = normalize_data_per_group(
        features, group=external_groups, drop_cols=["age"]
    )
    assert_frame_equal(actual, expected)
