"""A non-numeric column left among the features is not used, with a warning.

After ``drop_cols`` and the metadata columns (group, subject, ...) are removed, the
remaining columns are the features. A text column left there, such as sample names,
cannot be a feature: it is not used, and a ``UserWarning`` names it, instead of the
analysis failing on it. Functions that return the table they were given keep it
unchanged in the result.

The warning points at the line calling acore, so it is checked to come from this file.
"""

import warnings

import numpy as np
import pandas as pd
import pytest

from acore import (
    batch_correction,
    correlation_analysis,
    differential_regulation,
    imputation_analysis,
    normalization,
)
from acore.exploratory_analysis import decomposition, qc
from acore.utils import numeric_features

MATCH = r"Non-numeric columns \['sample'\]"


@pytest.fixture
def data() -> pd.DataFrame:
    rng = np.random.default_rng(1)
    features = pd.DataFrame(
        rng.normal(10, 1, size=(8, 4)),
        columns=["protein_a", "protein_b", "protein_c", "protein_d"],
        index=[f"S{number}" for number in range(1, 9)],
    )
    return features.assign(
        sample=features.index,
        group=["A"] * 4 + ["B"] * 4,
        batch=["b1", "b2"] * 4,
    )


def warns_here(match: str = MATCH):
    """Expect the UserWarning, raised at the caller's line in this file."""
    return pytest.warns(UserWarning, match=match)


def assert_from_this_file(record) -> None:
    (warning,) = [w for w in record if "Non-numeric columns" in str(w.message)]
    assert warning.filename == __file__


class TestNumericFeatures:
    def test_returns_numeric_columns_and_warns(self):
        data = pd.DataFrame(
            {"a": [1.0], "sample": ["S1"], "b": [2], "flag": [True]},
        )
        with warns_here(r"\['sample', 'flag'\] are not used as features\. List"):
            result = numeric_features(data)
        assert list(result.columns) == ["a", "b"]

    def test_returned_says_they_are_kept(self):
        data = pd.DataFrame({"a": [1.0], "sample": ["S1"]})
        with warns_here("returned unchanged"):
            numeric_features(data, returned=True)

    def test_names_the_parameter(self):
        data = pd.DataFrame({"a": [1.0], "sample": ["S1"]})
        with warns_here("List them in drop_columns"):
            numeric_features(data, parameter="drop_columns")

    def test_numeric_data_does_not_warn(self):
        data = pd.DataFrame({"a": [1.0], "b": [2]})
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            result = numeric_features(data)
        pd.testing.assert_frame_equal(result, data)


class TestFeatureOnlyResults:
    """The non-numeric column is not used and not in the result."""

    def test_sample_qc(self, data):
        with warns_here() as record:
            result = qc.sample_qc(data.drop(columns="batch"), group="group")
        assert_from_this_file(record)
        expected = qc.sample_qc(data.drop(columns=["batch", "sample"]), group="group")
        pd.testing.assert_frame_equal(result, expected)

    def test_feature_qc(self, data):
        with warns_here() as record:
            result = qc.feature_qc(
                data, group="group", qc=None, blank=None, drop_cols=["batch"]
            )
        assert_from_this_file(record)
        assert "sample" not in result.index

    def test_run_pca(self, data):
        with warns_here() as record:
            decomposition.run_pca(data, group="group", drop_cols=["batch"])
        assert_from_this_file(record)

    @pytest.mark.parametrize("subject", [None, "batch"])
    def test_run_ttest(self, data, subject):
        """Paired (by batch) and unpaired."""
        with warns_here() as record:
            result = differential_regulation.run_ttest(
                data,
                condition1="A",
                condition2="B",
                group="group",
                subject=subject,
                drop_cols=None if subject else ["batch"],
            )
        assert_from_this_file(record)
        assert "sample" not in result["identifier"].tolist()

    def test_run_correlation(self, data):
        with warns_here() as record:
            result = correlation_analysis.run_correlation(
                data, group="group", drop_cols=["batch"]
            )
        assert_from_this_file(record)
        assert "sample" not in set(result["node1"]) | set(result["node2"])


class TestReturnedUnchanged:
    """The non-numeric column is not used, but kept unchanged in the result."""

    def test_normalize_data(self, data):
        with warns_here("returned unchanged") as record:
            result = normalization.normalize_data(
                data, method="median", drop_cols=["group", "batch"]
            )
        assert_from_this_file(record)
        assert result["sample"].tolist() == data["sample"].tolist()

    def test_combat_batch_correction(self, data):
        # imported on the first call, the import resets the warnings hook pytest uses
        pytest.importorskip("inmoose.pycombat")
        with warns_here("returned unchanged") as record:
            result = batch_correction.combat_batch_correction(
                data, batch_col="batch", drop_cols=["group"]
            )
        assert_from_this_file(record)
        assert result["sample"].tolist() == data["sample"].tolist()

    def test_imputation_normal_distribution(self, data):
        data = data.mask(data == data.iloc[0, 0])
        with warns_here("returned unchanged") as record:
            result = imputation_analysis.imputation_normal_distribution(
                data, drop_cols=["batch"], group="group"
            )
        assert_from_this_file(record)
        assert result["sample"].tolist() == data["sample"].tolist()

    @pytest.mark.parametrize(
        "impute",
        [
            imputation_analysis.imputation_zeros,
            imputation_analysis.imputation_half_minimum,
        ],
    )
    def test_select_imputation_targets(self, data, impute):
        with warns_here("returned unchanged") as record:
            result = impute(data, drop_cols=["batch"], group="group")
        assert_from_this_file(record)
        assert result["sample"].tolist() == data["sample"].tolist()
