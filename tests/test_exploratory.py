import unittest

import numpy as np
import pandas as pd
import pytest

import acore.exploratory_analysis as ea


class TestExtractMissing(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame(
            {
                "group": ["A", "A", "B", "B"],
                "sample": ["S1", "S2", "S3", "S4"],
                "protein1": [1.4, 2.2, None, 4.2],
                "protein2": [5.6, None, None, 8.1],
                "protein3": [9.1, 10.01, 11.2, 12.9],
            }
        )

    def test_extract_number_missing(self):
        min_valid = 2
        expected_result = ["protein1", "protein3"]

        result = ea.missing.extract_number_missing(
            self.data, min_valid, drop_cols=["sample"], group="group"
        )

        self.assertEqual(result, expected_result)

    def test_extract_percentage_missing(self):
        missing_max = 0.2
        expected_result = ["protein1", "protein3"]

        result = ea.missing.extract_percentage_missing(
            self.data, missing_max, drop_cols=["sample"], group="group"
        )

        self.assertEqual(result, expected_result)


class TestDimensionalityReduction(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame(
            {
                "group": ["A", "A", "B", "B"],
                "protein1": [1.4, 2.2, 5.3, 4.2],
                "protein2": [5.6, 0.3, 2.1, 8.1],
                "protein3": [9.1, 10.01, 11.2, 12.9],
            }
        )

    def test_run_pca(self):
        components = 2
        expected_result = (
            pd.DataFrame(
                {
                    "group": ["A", "A", "B", "B"],
                    "x": [0.877154, -3.883458, -1.550791, 4.557095],
                    "y": [-2.815737, -0.420979, 2.278209, 0.958507],
                }
            ),
            pd.DataFrame(
                {
                    "x": [0.958489, 0.092382, 0.269749],
                    "y": [-0.235412, 0.790179, 0.565861],
                    "value": [0.986975, 0.795561, 0.626868],
                },
                index=["protein2", "protein1", "protein3"],
            ),
            pd.Series([0.71760534, 0.26139782]),
        )
        exp_dict = {
            "x": "PC1 (0.72)",
            "y": "PC2 (0.26)",
            "value": "feature_communality",
            "group": "group",
        }
        result, annotation = ea.decomposition.run_pca(
            self.data,
            drop_cols=[],
            annotation_cols=[],
            group="group",
            components=components,
            dropna=True,
        )
        assert annotation == exp_dict
        # results: tuple of 3 DFs: components, loadings, explained_variance
        pd.testing.assert_frame_equal(result[0], expected_result[0], check_exact=False)
        pd.testing.assert_frame_equal(result[1], expected_result[1], check_exact=False)
        pd.testing.assert_series_equal(
            pd.Series(result[2]),
            expected_result[2],
            check_exact=False,
            check_dtype=False,
        )

    def test_run_pca_warns_for_missing_annotation_columns(self):
        with self.assertWarnsRegex(UserWarning, "Annotation columns not found.*sample"):
            (result, _, _), _ = ea.decomposition.run_pca(
                self.data,
                annotation_cols=["sample"],
                group="group",
                components=2,
            )
        self.assertListEqual(result.columns.tolist(), ["group", "x", "y"])

    def test_run_pca_annotation_from_index(self):
        data = self.data.set_index(pd.Index(["S1", "S2", "S3", "S4"], name="Sample ID"))
        (result, _, _), _ = ea.decomposition.run_pca(
            data, annotation_cols=["Sample ID"], group="group", components=2
        )
        self.assertListEqual(result["Sample ID"].tolist(), ["S1", "S2", "S3", "S4"])

    def test_run_tsne(self):
        components = 2
        # method="exact" is used as the default Barnes-Hut approximation (float32)
        # gives different results on arm64 and x64 for this tiny dataset.
        expected_result = pd.DataFrame(
            {
                "group": ["A", "A", "B", "B"],
                "x": [40.735077, 207.908371, 23.888744, -143.473709],
                "y": [192.089203, 8.426460, -158.064987, 25.697359],
            }
        )
        # not that

        result, _ = ea.decomposition.run_tsne(
            self.data,
            drop_cols=["sample", "subject"],
            group="group",
            components=components,
            perplexity=3,
            max_iter=1000,
            init="pca",
            dropna=True,
            method="exact",
            random_state=0,
        )
        pd.testing.assert_frame_equal(
            result, expected_result, check_exact=False, check_dtype=False
        )

    def test_run_umap(self):
        result, args = ea.decomposition.run_umap(
            self.data,
            drop_cols=["sample", "subject"],
            group="group",
            n_neighbors=10,
            min_dist=0.3,
            metric="cosine",
            dropna=True,
        )

        # The embedding is the table itself, so a plotting tool can take it as it is.
        self.assertIsInstance(result, pd.DataFrame)
        self.assertListEqual(result.columns.tolist(), ["group", "x", "y"])
        self.assertEqual(len(result), len(self.data))
        self.assertDictEqual(args, {"x": "UMAP1", "y": "UMAP2"})

    def test_run_tsne_and_umap_return_an_empty_table_without_numeric_columns(self):
        data = self.data[["group"]]

        for run in (ea.decomposition.run_tsne, ea.decomposition.run_umap):
            result, args = run(data, group="group")

            self.assertIsInstance(result, pd.DataFrame)
            self.assertTrue(result.empty)
            self.assertDictEqual(args, {})

    def test_run_umap_more_components(self):
        # UMAP needs more samples than components for its spectral initialisation
        rng = np.random.default_rng(0)
        data = pd.DataFrame(rng.normal(size=(30, 8)))
        data["group"] = ["a", "b"] * 15
        result, args = ea.decomposition.run_umap(data, components=5)
        self.assertEqual(["group", "x", "y", "z", "3", "4"], list(result.columns))
        self.assertEqual({"x": "UMAP1", "y": "UMAP2", "z": "UMAP3"}, args)


if __name__ == "__main__":
    unittest.main()


# run_pca works for as many components as the data allows
@pytest.fixture
def two_features():
    return pd.DataFrame(
        {
            "group": ["A", "A", "A", "B", "B", "B"],
            "protein1": [1.0, 2.0, 3.0, 4.0, 5.0, 7.0],
            "protein2": [2.0, 1.0, 4.0, 3.0, 6.0, 5.0],
        }
    )


def test_run_pca_keeps_as_many_components_as_there_are_features(two_features):
    # Given two features
    # When two components are kept
    (components, loadings, var_exp), args = ea.decomposition.run_pca(
        two_features, components=2
    )

    # Then each sample gets both components and all the variance is explained
    assert list(components.columns) == ["group", "x", "y"]
    assert len(components) == 6
    assert list(loadings.columns) == ["x", "y", "value"]
    assert sum(var_exp) == pytest.approx(1.0)
    assert set(args) == {"x", "y", "value", "group"}


def test_run_pca_keeps_a_single_component(two_features):
    # Given two features
    # When one component is kept
    (components, loadings, var_exp), args = ea.decomposition.run_pca(
        two_features, components=1
    )

    # Then each sample gets only the first component, and there is no y-axis title
    assert list(components.columns) == ["group", "x"]
    assert list(loadings.columns) == ["x", "value"]
    assert len(var_exp) == 1
    assert set(args) == {"x", "value", "group"}


def test_run_pca_names_the_limit_when_asked_for_too_many_components(two_features):
    # Given two features
    # When three components are asked for
    # Then the error says how many components the data allows
    with pytest.raises(ValueError, match=r"components=3.*at most 2"):
        ea.decomposition.run_pca(two_features, components=3)
class TestSampleQC(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame(
            {
                "f1": [1.0, 2.0, 1.0, 5.0, np.nan],
                "f2": [2.0, 4.0, 3.0, 4.0, 1.0],
                "f3": [3.0, 6.0, 2.0, 3.0, np.nan],
                "f4": [4.0, 8.0, 4.0, 2.0, np.nan],
            },
            index=pd.Index(["S1", "S2", "S3", "S4", "S5"], name="sample"),
        )
        self.groups = pd.Series(["A", "A", "A", "B", "B"], index=self.data.index)

    def test_sample_qc_with_series(self):
        result = ea.qc.sample_qc(self.data, group=self.groups)
        corr = self.data.T.corr()
        expected = pd.DataFrame(
            {
                "group": self.groups.rename("group"),
                "missing_pct": [0.0, 0.0, 0.0, 0.0, 75.0],
                "median_peer_r": [
                    np.median([corr.loc["S1", "S2"], corr.loc["S1", "S3"]]),
                    np.median([corr.loc["S2", "S1"], corr.loc["S2", "S3"]]),
                    np.median([corr.loc["S3", "S1"], corr.loc["S3", "S2"]]),
                    np.nan,
                    np.nan,
                ],
                "peers_compared": [2, 2, 2, 0, 0],
            },
            index=self.data.index,
        )
        pd.testing.assert_frame_equal(result, expected)

    def test_sample_qc_with_column(self):
        data = self.data.assign(group=self.groups)
        result = ea.qc.sample_qc(data, group="group")
        expected = ea.qc.sample_qc(self.data, group=self.groups)
        pd.testing.assert_frame_equal(result, expected)


class TestFeatureQC(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame(
            {
                "f1": [10.0, 12.0, np.nan, 8.0, 10.0, 11.0, 8.0, 1.0],
                "f2": [5.0, np.nan, np.nan, 6.0, 4.0, np.nan, 4.0, 9.0],
                "f3": [1.0, 1.0, 2.0, 2.0, 2.0, 2.0, np.nan, np.nan],
            },
            index=pd.Index(["A1", "A2", "B1", "B2", "Q1", "Q2", "K1", "K2"]),
        )
        self.groups = pd.Series(
            ["A", "A", "B", "B", "QC", "QC", "Blank", "Blank"], index=self.data.index
        )

    def test_feature_qc_with_series(self):
        result = ea.qc.feature_qc(self.data, group=self.groups, missing_max=0.2)
        study = self.data.loc[["A1", "A2", "B1", "B2"]]
        blanks = self.data.loc[["K1", "K2"]]
        expected = pd.DataFrame(
            {
                "missing_pct_A": [0.0, 50.0, 0.0],
                "missing_pct_B": [50.0, 50.0, 0.0],
                "worst_group_missing_pct": [50.0, 50.0, 0.0],
                "coverage_flag": [True, True, False],
                "qc_missing_pct": [0.0, 50.0, 0.0],
                "qc_cv_pct": [
                    ea.variation.calculate_coefficient_variation(
                        self.data.loc[["Q1", "Q2"], ["f1"]]
                    ).iloc[0],
                    np.nan,
                    0.0,
                ],
                "blanks_observed": [2, 2, 0],
                "blank_to_study": blanks.mean().div(study.mean()).to_list(),
                # f1: 4.5 / 10 is not above 0.5, f2: 6.5 / 5.5 is
                "blank_flag": [False, True, False],
            },
            index=self.data.columns,
        )
        pd.testing.assert_frame_equal(result, expected)

    def test_feature_qc_with_column(self):
        data = self.data.assign(group=self.groups)
        result = ea.qc.feature_qc(data, group="group")
        expected = ea.qc.feature_qc(self.data, group=self.groups)
        pd.testing.assert_frame_equal(result, expected)

    def test_feature_qc_without_controls(self):
        result = ea.qc.feature_qc(self.data, group=self.groups, qc=None, blank=None)
        self.assertEqual(
            ["missing_pct_A", "missing_pct_B", "missing_pct_Blank", "missing_pct_QC"],
            [col for col in result.columns if col.startswith("missing_pct_")],
        )
        self.assertTrue(result["qc_cv_pct"].isna().all())
        self.assertFalse(result["blank_flag"].any())


def test_get_coefficient_variation_without_group():
    data = pd.DataFrame(
        {"protein_a": [1.0, 2.0, 3.0, 4.0], "protein_b": [4.0, 5.0, 6.0, 7.0]},
        index=pd.Index(["s1", "s2", "s3", "s4"], name="sample"),
    )
    result = ea.variation.get_coefficient_variation(data)
    assert list(result.columns) == ["name", "mean_log2", "mean", "coef_of_var"]
    assert result["name"].tolist() == ["protein_a", "protein_b"]
    expected = ea.variation.calculate_coefficient_variation(data)
    np.testing.assert_allclose(result["coef_of_var"], expected.values)

    grouped = ea.variation.get_coefficient_variation(
        data, group=pd.Series(["a", "a", "b", "b"], index=data.index, name="group")
    )
    assert list(grouped.columns) == [
        "name",
        "mean_log2",
        "mean",
        "coef_of_var",
        "group",
    ]
    assert len(grouped) == 4
