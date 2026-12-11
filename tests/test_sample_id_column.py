"""Sample IDs given as a named column instead of the table's index.

A table read from a file, such as a CSV, has its sample IDs in a column. Each
function below takes the name of that column as ``sample_id_col`` and must give the
same result as for the same table with the sample IDs as its index.
"""

import numpy as np
import pandas as pd
import pytest

import acore.correlation_analysis as ca
import acore.differential_regulation as dr
from acore.exploratory_analysis import missing, variation
from acore.filter_metabolomics import filter_blanks, filter_by_missingness, filter_cv


@pytest.fixture
def metabolomics_with_sample_column():
    """Blanks, QCs and samples, with the sample IDs in the column 'sample'."""
    nan = float("nan")
    return pd.DataFrame(
        {
            "F1": [1.0, 1.0, 10.0, 11.0, 30.0, 10.0, 12.0, 50.0],
            "sample": ["B1", "B2", "QC1", "QC2", "QC3", "S1", "S2", "S3"],
            "F2": [8.0, 9.0, 10.0, 10.0, 10.0, 10.0, 11.0, 12.0],
            "F3": [nan, nan, 5.0, 6.0, 5.0, nan, nan, 5.0],
        }
    )


# filter_by_missingness, filter_cv and filter_blanks return the filtered table with
# the sample ID column where it was
def test_filter_by_missingness_reads_the_sample_ids_from_a_named_column(
    metabolomics_with_sample_column,
):
    # Given the sample IDs in the column 'sample'
    data = metabolomics_with_sample_column
    samples = ["S1", "S2", "S3"]

    # When the features are filtered by missingness with that column named
    result = filter_by_missingness(
        data, method="classic", samples=samples, sample_id_col="sample"
    )

    # Then the sparse feature is removed and the sample ID column is kept in place
    expected = data[["F1", "sample", "F2"]]
    pd.testing.assert_frame_equal(result, expected)


def test_filter_by_missingness_keeps_working_with_sample_ids_as_index(
    metabolomics_with_sample_column,
):
    # Given the sample IDs as the index
    data = metabolomics_with_sample_column.set_index("sample")

    # When the features are filtered without naming a sample ID column
    result = filter_by_missingness(data, method="classic", samples=["S1", "S2", "S3"])

    # Then the result is the same table as before, indexed by the sample IDs
    pd.testing.assert_frame_equal(result, data[["F1", "F2"]])


def test_filter_by_missingness_modified_reads_groups_by_sample_id(
    metabolomics_with_sample_column,
):
    # Given the sample IDs in a column and conditions listed by sample ID
    data = metabolomics_with_sample_column
    groups = {"qc": ["QC1", "QC2", "QC3"], "samples": ["S1", "S2", "S3"]}

    # When the features are filtered per condition with that column named
    result = filter_by_missingness(
        data, method="modified", groups=groups, sample_id_col="sample"
    )

    # Then the result matches the one for the sample IDs as the index
    by_index = filter_by_missingness(
        data.set_index("sample"), method="modified", groups=groups
    )
    pd.testing.assert_frame_equal(result.set_index("sample"), by_index)


def test_filter_cv_reads_the_sample_ids_from_a_named_column(
    metabolomics_with_sample_column,
):
    # Given the sample IDs in the column 'sample'
    data = metabolomics_with_sample_column
    samples = ["S1", "S2", "S3"]
    qcs = ["QC1", "QC2", "QC3"]

    # When the features are filtered by their CV with that column named
    result = filter_cv(data, samples=samples, qcs=qcs, sample_id_col="sample")

    # Then the result matches the one for the sample IDs as the index, with the
    # sample ID column kept in place
    by_index = filter_cv(data.set_index("sample"), samples=samples, qcs=qcs)
    pd.testing.assert_frame_equal(result.set_index("sample"), by_index)
    assert list(result.columns) == [
        column for column in data.columns if column in result.columns
    ]
    assert "sample" in result.columns


def test_filter_blanks_reads_the_sample_ids_from_a_named_column(
    metabolomics_with_sample_column,
):
    # Given the sample IDs in the column 'sample'
    data = metabolomics_with_sample_column.drop(columns=["F3"])
    blanks = ["B1", "B2"]
    samples = ["S1", "S2", "S3"]

    # When the features found in the blanks are filtered with that column named
    result = filter_blanks(data, blanks=blanks, samples=samples, sample_id_col="sample")

    # Then the feature high in the blanks is removed and the sample IDs are kept
    expected = data[["F1", "sample"]]
    pd.testing.assert_frame_equal(result, expected)


def test_a_sample_id_column_that_is_not_in_the_table_is_named_in_the_error(
    metabolomics_with_sample_column,
):
    # Given a table without the column 'sample_name'
    data = metabolomics_with_sample_column

    # When it is named as the sample ID column
    # Then the error names the argument and the missing column
    with pytest.raises(ValueError, match=r"sample_id_col='sample_name'"):
        filter_blanks(data, blanks=["B1"], samples=["S1"], sample_id_col="sample_name")


@pytest.fixture
def proteomics_with_sample_column():
    """Two groups of four samples, with the sample IDs in the column 'sample'."""
    rng = np.random.default_rng(7)
    values = rng.normal(20.0, 1.0, size=(8, 3))
    values[0, 1] = np.nan
    values[5, 2] = np.nan
    data = pd.DataFrame(values, columns=["P1", "P2", "P3"])
    data.insert(0, "sample", [f"S{number}" for number in range(8)])
    data.insert(1, "group", ["A"] * 4 + ["B"] * 4)
    return data


# extract_number_missing, extract_percentage_missing, get_coefficient_variation,
# run_efficient_correlation and run_anova never treat the sample IDs as a feature
@pytest.mark.parametrize("group", [None, "group"])
def test_extract_number_missing_reads_the_sample_ids_from_a_named_column(
    proteomics_with_sample_column, group
):
    # Given the sample IDs in the column 'sample'
    data = proteomics_with_sample_column
    drop_cols = None if group else ["group"]

    # When the features with enough valid values are listed with that column named
    result = missing.extract_number_missing(
        data, min_valid=4, drop_cols=drop_cols, group=group, sample_id_col="sample"
    )

    # Then the list matches the one for the sample IDs as the index
    by_index = missing.extract_number_missing(
        data.set_index("sample"), min_valid=4, drop_cols=drop_cols, group=group
    )
    assert result == by_index
    assert "sample" not in result


@pytest.mark.parametrize("group", [None, "group"])
def test_extract_percentage_missing_reads_the_sample_ids_from_a_named_column(
    proteomics_with_sample_column, group
):
    # Given the sample IDs in the column 'sample'
    data = proteomics_with_sample_column
    drop_cols = None if group else ["group"]

    # When the features with few missing values are listed with that column named
    result = missing.extract_percentage_missing(
        data,
        missing_max=0.2,
        drop_cols=drop_cols,
        group=group,
        sample_id_col="sample",
    )

    # Then the list matches the one for the sample IDs as the index
    by_index = missing.extract_percentage_missing(
        data.set_index("sample"), missing_max=0.2, drop_cols=drop_cols, group=group
    )
    # with group=None the labels come back as a pandas Index, not a list
    assert list(result) == list(by_index)
    assert "sample" not in result


def test_get_coefficient_variation_reads_the_sample_ids_from_a_named_column(
    proteomics_with_sample_column,
):
    # Given intensities with the sample IDs in the column 'sample'
    data = proteomics_with_sample_column

    # When the coefficients of variation are computed with that column named
    result = variation.get_coefficient_variation(
        data, group="group", sample_id_col="sample"
    )

    # Then the table matches the one for the sample IDs as the index
    by_index = variation.get_coefficient_variation(
        data.set_index("sample"), group="group"
    )
    pd.testing.assert_frame_equal(result, by_index)
    assert "sample" not in set(result["name"])


@pytest.mark.parametrize("method", ["pearson", "spearman"])
def test_run_efficient_correlation_reads_the_sample_ids_from_a_named_column(
    proteomics_with_sample_column, method
):
    # Given complete measurements with the sample IDs in the column 'sample'
    data = proteomics_with_sample_column.drop(columns=["group"]).dropna()

    # When the correlations are computed with that column named
    r, p = ca.run_efficient_correlation(data, method=method, sample_id_col="sample")

    # Then they match the ones for the sample IDs as the index
    r_by_index, p_by_index = ca.run_efficient_correlation(
        data.set_index("sample"), method=method
    )
    np.testing.assert_array_equal(r, r_by_index)
    np.testing.assert_array_equal(p, p_by_index)


def test_run_anova_reads_the_sample_ids_from_a_named_column(
    proteomics_with_sample_column,
):
    # Given the sample IDs in the column 'sample'
    data = proteomics_with_sample_column

    # When the groups are compared with that column named
    result = dr.run_anova(data, group="group", sample_id_col="sample")

    # Then the result matches the one for the sample IDs as the index
    by_index = dr.run_anova(data.set_index("sample"), group="group")
    pd.testing.assert_frame_equal(result, by_index)


def test_run_anova_does_not_warn_when_the_sample_id_column_is_also_in_drop_cols(
    proteomics_with_sample_column,
    recwarn,
):
    # Given the sample ID column named and also listed in drop_cols
    data = proteomics_with_sample_column

    # When the groups are compared
    result = dr.run_anova(
        data, group="group", drop_cols=["sample"], sample_id_col="sample"
    )

    # Then no column is reported missing from drop_cols and every protein is tested
    assert not [w for w in recwarn if "drop_cols" in str(w.message)]
    assert set(result["identifier"]) == {"P1", "P2", "P3"}
