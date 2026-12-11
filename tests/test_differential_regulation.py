import unittest

import numpy as np
import pandas as pd
import pingouin as pg
import pytest

import acore.differential_regulation as dr
from acore.types.differential_analysis import TtestSchema


class TestCalculateTtest(unittest.TestCase):
    def setUp(self):
        self.data = {
            "subject": [1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4],
            "sample": [
                "S1",
                "S2",
                "S3",
                "S4",
                "S5",
                "S6",
                "S7",
                "S8",
                "S9",
                "S10",
                "S11",
                "S12",
            ],
            "group": ["A", "B", "C", "A", "B", "C", "A", "B", "C", "A", "B", "C"],
            "protein": [
                1.4,
                6.2,
                9.03,
                2.3,
                7.4,
                14.01,
                4.5,
                9.6,
                10.4,
                7.5,
                11.6,
                16.4,
            ],
            "group2": ["a", "a", "a", "a", "a", "a", "b", "b", "b", "b", "b", "b"],
        }
        self.df = pd.DataFrame(self.data)

    def test_ttest_ind(self):
        data = {
            "group1": [1.3, 1.2, 0.2, 2.2, 3.3, 8.43],
            "group2": [1.4, 6.2, 7.3, 0.4, 1.5, 0.6],
        }
        df = pd.DataFrame(data)

        condition1 = "group1"
        condition2 = "group2"
        is_logged = True
        non_par = False

        expected_result = pg.ttest(df[condition1], df[condition2], paired=False)
        result = dr.tests.calculate_ttest(
            df, condition1, condition2, is_logged=is_logged, non_par=non_par
        )

        self.assertAlmostEqual(result[0], expected_result["T"].values[0])
        self.assertAlmostEqual(result[1], expected_result["p-val"].values[0])

    def test_mann_whitney(self):
        data = {"group1": [1, 2, 3, 4, 5], "group2": [2, 4, 6, 8, 10]}
        df = pd.DataFrame(data)

        condition1 = "group1"
        condition2 = "group2"
        is_logged = True
        non_par = True

        expected_result = pg.mwu(df[condition1], df[condition2])
        result = dr.tests.calculate_ttest(
            df, condition1, condition2, is_logged=is_logged, non_par=non_par
        )

        self.assertAlmostEqual(result[0], expected_result["U-val"].values[0])
        self.assertAlmostEqual(result[1], expected_result["p-val"].values[0])

    def test_calculate_anova(self):
        column = "protein"
        group = "group"

        expected_result = pg.anova(data=self.df, dv=column, between=group)
        expected_t, expected_df1, expected_df2, expected_pvalue = expected_result[
            ["F", "ddof1", "ddof2", "p-unc"]
        ].values[0]

        result = dr.tests.calculate_anova(self.df, column, group=group)

        self.assertEqual(result[1], expected_df1)
        self.assertEqual(result[2], expected_df2)
        self.assertEqual(result[3], expected_t)
        self.assertEqual(result[4], expected_pvalue)

    def test_calculate_ancova(self):
        column = "protein"
        group = "group"
        covariates = []

        expected_result = pg.ancova(
            data=self.df, dv=column, between=group, covar=covariates
        )
        expected_t, expected_df, expected_pvalue = expected_result.loc[
            expected_result["Source"] == group, ["F", "DF", "p-unc"]
        ].values[0]

        result = dr.tests.calculate_ancova(
            self.df, column, group=group, covariates=covariates
        )

        self.assertEqual(result[1], expected_df)
        self.assertEqual(result[2], expected_df)
        self.assertEqual(result[3], expected_t)
        self.assertEqual(result[4], expected_pvalue)

    def test_calculate_repeated_measures_anova(self):
        """Source     SS  DF      MS         F     p-unc       ng2  eps
        0  group   1.50   1   1.500  0.087642  0.795106  0.032609  1.0
        1  Error  34.23   2  17.115       NaN       NaN       NaN  NaN"""
        column = "protein"
        subject = "subject"
        within = "group"

        expected_result = pg.rm_anova(
            data=self.df,
            dv=column,
            within=within,
            subject=subject,
            detailed=True,
            correction=True,
        )
        expected_t, expected_pvalue = expected_result.loc[
            0, ["F", "p-unc"]
        ].values.tolist()
        expected_df1, expected_df2 = expected_result["DF"]
        result = dr.tests.calculate_repeated_measures_anova(
            self.df, column, subject=subject, within=within
        )

        self.assertEqual(result[1], expected_df1)
        self.assertEqual(result[2], expected_df2)
        self.assertEqual(result[3], expected_t)
        self.assertEqual(result[4], expected_pvalue)

    def test_calculate_mixed_anova(self):
        column = "protein"
        subject = "subject"
        within = "group"
        between = "group2"

        expected_result = pg.mixed_anova(
            data=self.df,
            dv=column,
            within=within,
            between=between,
            subject=subject,
            correction=True,
        )
        expected_result["identifier"] = column
        expected_result = expected_result[
            ["identifier", "DF1", "DF2", "F", "p-unc", "Source"]
        ]

        result = dr.tests.calculate_mixed_anova(
            self.df, column, subject=subject, within=within, between=between
        )

        self.assertEqual(result.values.tolist(), expected_result.values.tolist())


class TestRunTtestUnloggedFoldChange(unittest.TestCase):
    """run_ttest with is_logged=False reports both FC and log2FC."""

    def setUp(self):
        self.df = pd.DataFrame(
            {
                "subject": [1, 2, 3, 4, 1, 2, 3, 4],
                "group": ["A", "A", "A", "A", "B", "B", "B", "B"],
                "protein": [1.4, 2.3, 4.5, 7.5, 6.2, 7.4, 9.6, 11.6],
            }
        )

    def test_fc_and_log2fc_columns_present(self):
        result = dr.run_ttest(
            self.df,
            condition1="A",
            condition2="B",
            drop_cols=None,
            subject="subject",
            is_logged=False,
        )
        self.assertIn("FC", result.columns)
        self.assertIn("log2FC", result.columns)
        # log2FC must be derived from FC
        self.assertAlmostEqual(
            result["log2FC"].iloc[0], np.log2(result["FC"].iloc[0]), places=10
        )

    def test_fc_is_ratio_of_means(self):
        result = dr.run_ttest(
            self.df,
            condition1="B",
            condition2="A",
            drop_cols=None,
            subject="subject",
            is_logged=False,
        )
        expected_fc = (
            self.df.loc[self.df["group"] == "B", "protein"].mean()
            / self.df.loc[self.df["group"] == "A", "protein"].mean()
        )
        self.assertAlmostEqual(result["FC"].iloc[0], expected_fc)
        self.assertAlmostEqual(result["log2FC"].iloc[0], np.log2(expected_fc))

    def test_output_validates_and_handles_missing_test_result(self):
        df = self.df.copy()
        df[123] = 1

        result = dr.run_ttest(
            df,
            condition1="A",
            condition2="B",
            drop_cols=["subject"],
            subject=None,
        )

        TtestSchema.validate(result)
        constant_row = result.loc[result["identifier"] == "123"].iloc[0]
        self.assertFalse(constant_row["rejected"])


class TestRunTtestSubjectOptional(unittest.TestCase):
    """Tests that run_ttest needs no subject column."""

    def setUp(self):
        self.df_without_subject = pd.DataFrame(
            {
                "group": ["A", "A", "A", "A", "B", "B", "B", "B"],
                "protein": [1.4, 2.3, 4.5, 7.5, 6.2, 7.4, 9.6, 11.6],
            }
        )

    def test_unpaired_test_runs_when_subject_is_not_given(self):
        # Given a table with no subject column
        df = self.df_without_subject

        # When an unpaired test is run without naming a subject
        result = dr.run_ttest(df, condition1="A", condition2="B", group="group")

        # Then it returns the test result
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_unpaired_test_matches_the_result_when_subject_is_none(self):
        # Given a table with no subject column
        df = self.df_without_subject

        # When the subject is left out and when it is passed as None
        left_out = dr.run_ttest(df, condition1="A", condition2="B", group="group")
        explicit_none = dr.run_ttest(
            df, condition1="A", condition2="B", group="group", subject=None
        )

        # Then the results are identical
        pd.testing.assert_frame_equal(left_out, explicit_none)

    def test_unpaired_test_ignores_a_text_identifier_column_left_in_the_table(self):
        # Given a table with a text subject column that was not dropped
        df = self.df_without_subject.copy()
        df["subject"] = ["s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8"]

        # When an unpaired test is run without naming it as the subject
        result = dr.run_ttest(df, condition1="A", condition2="B", group="group")

        # Then only the numeric column is tested
        self.assertEqual(result["identifier"].tolist(), ["protein"])


class TestDropColsOptional(unittest.TestCase):
    """Tests that drop_cols=None and drop_cols=[] are handled correctly in all functions."""

    def setUp(self):
        # Two-group dataset without extra non-protein columns
        # (demonstrating that drop_cols=None works when the df is already clean)
        self.data_2groups = {
            "subject": [1, 2, 3, 4, 1, 2, 3, 4],
            "group": ["A", "A", "A", "A", "B", "B", "B", "B"],
            "protein": [1.4, 2.3, 4.5, 7.5, 6.2, 7.4, 9.6, 11.6],
        }
        self.df_2groups = pd.DataFrame(self.data_2groups)

        # Three-group dataset without extra non-protein columns
        self.data_3groups = {
            "subject": [1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4],
            "group": ["A", "A", "A", "A", "B", "B", "B", "B", "C", "C", "C", "C"],
            "protein": [1.4, 2.3, 4.5, 7.5, 6.2, 7.4, 9.6, 11.6, 9.0, 14.0, 10.4, 16.4],
        }
        self.df_3groups = pd.DataFrame(self.data_3groups)

    def test_run_ttest_drop_cols_none(self):
        """run_ttest should not crash when drop_cols=None."""
        result = dr.run_ttest(
            self.df_2groups,
            condition1="A",
            condition2="B",
            drop_cols=None,
            group="group",
            subject="subject",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_ttest_drop_cols_empty(self):
        """run_ttest should not crash when drop_cols=[]."""
        result = dr.run_ttest(
            self.df_2groups,
            condition1="A",
            condition2="B",
            drop_cols=[],
            group="group",
            subject="subject",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_ttest_drop_cols_none_matches_empty(self):
        """run_ttest results with drop_cols=None and drop_cols=[] should be identical."""
        result_none = dr.run_ttest(
            self.df_2groups,
            condition1="A",
            condition2="B",
            drop_cols=None,
            group="group",
            subject="subject",
        )
        result_empty = dr.run_ttest(
            self.df_2groups,
            condition1="A",
            condition2="B",
            drop_cols=[],
            group="group",
            subject="subject",
        )
        pd.testing.assert_frame_equal(result_none, result_empty)

    def test_run_anova_two_groups_drop_cols_none(self):
        """run_anova should not crash when drop_cols=None (2-group case)."""
        result = dr.run_anova(
            self.df_2groups,
            drop_cols=None,
            subject="subject",
            group="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_anova_two_groups_drop_cols_empty(self):
        """run_anova should not crash when drop_cols=[] (2-group case)."""
        result = dr.run_anova(
            self.df_2groups,
            drop_cols=[],
            subject="subject",
            group="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_anova_three_groups_drop_cols_none(self):
        """run_anova should not crash when drop_cols=None (>2-group case, unpaired)."""
        result = dr.run_anova(
            self.df_3groups,
            drop_cols=None,
            subject=None,
            group="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_anova_three_groups_drop_cols_empty(self):
        """run_anova should not crash when drop_cols=[] (>2-group case, unpaired)."""
        result = dr.run_anova(
            self.df_3groups,
            drop_cols=[],
            subject=None,
            group="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_anova_posthoc_comparisons(self):
        for subject in (None, "subject"):
            with self.subTest(subject=subject):
                result = dr.run_anova(
                    self.df_3groups,
                    drop_cols=[],
                    subject=subject,
                    group="group",
                )
                self.assertEqual(
                    set(
                        result[["posthoc comparison", "group1", "group2"]]
                        .drop_duplicates()
                        .itertuples(index=False, name=None)
                    ),
                    {("A~~B", "A", "B"), ("A~~C", "A", "C"), ("B~~C", "B", "C")},
                )
                self.assertEqual(
                    result.groupby(["identifier", "posthoc comparison"]).size().max(),
                    1,
                )

    def test_run_anova_distinguishes_omnibus_and_posthoc_rejections(self):
        result = dr.run_anova(
            self.df_3groups,
            drop_cols=[],
            subject=None,
            group="group",
        )

        self.assertIn("rejected", result.columns)
        self.assertIn("posthoc rejected", result.columns)
        pd.testing.assert_series_equal(
            result["rejected"],
            result["padj"] < 0.05,
            check_names=False,
        )
        pd.testing.assert_series_equal(
            result["posthoc rejected"],
            result["posthoc pvalue adj"] < 0.05,
            check_names=False,
        )
        self.assertEqual(
            result.groupby("identifier")["F-statistics"].nunique().max(), 1
        )

    def test_run_anova_paired_three_groups_drop_cols_none(self):
        """run_anova should not crash when drop_cols=None (>2-group paired case).

        This also verifies the fix for the inconsistency where subject was passed
        in drop_cols to run_repeated_measurements_anova (which still needs subject).
        """
        result = dr.run_anova(
            self.df_3groups,
            drop_cols=None,
            subject="subject",
            group="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)

    def test_run_anova_nested_subjects_three_groups_with_permutations(self):
        """Subjects nested in one group (with replicates) + permutations.

        Such data is not paired, so it takes the one-way ANOVA route and the
        permutation-based FDR must work there.
        """
        rng = np.random.default_rng(0)
        # each subject belongs to a single group and is measured four times
        df = pd.DataFrame(
            [
                {
                    "subject": f"{g}{i}",
                    "group": g,
                    **{f"f{k}": rng.normal() for k in range(4)},
                }
                for g in "ABC"
                for i in range(3)
                for _ in range(4)
            ]
        )
        result = dr.run_anova(df, subject="subject", group="group", permutations=10)
        self.assertIn("padj", result.columns)
        self.assertEqual(set(result["identifier"]), {f"f{k}" for k in range(4)})
        self.assertTrue((result["Method"] == "One-way anova").all())
        self.assertTrue(result["correction"].str.startswith("permutation FDR").all())

    def test_run_anova_truly_paired_with_permutations_falls_back(self):
        """Subjects in every group + permutations: warn and use the BH correction."""
        rng = np.random.default_rng(0)
        df = pd.DataFrame(
            [
                {
                    "subject": f"s{i}",
                    "group": g,
                    **{f"f{k}": rng.normal() for k in range(4)},
                }
                for g in "ABC"
                for i in range(6)
            ]
        )
        with self.assertWarns(UserWarning):
            result = dr.run_anova(df, subject="subject", group="group", permutations=10)
        self.assertIn("padj", result.columns)
        self.assertTrue(result["correction"].eq("fdr_bh").all())

    def test_run_ancova_nested_subjects_and_paired(self):
        """ANCOVA: nested subjects are fine (subject is no feature), paired raises."""
        rng = np.random.default_rng(0)

        def make(paired):
            return pd.DataFrame(
                [
                    {
                        "subject": f"s{i}" if paired else f"{g}{i}",
                        "group": g,
                        "age": rng.integers(20, 60),
                        **{f"f{k}": rng.normal() for k in range(4)},
                    }
                    for g in "ABC"
                    for i in range(4)
                ]
            )

        result = dr.run_ancova(
            make(False), covariates=["age"], subject="subject", group="group"
        )
        self.assertTrue(result["correction"].eq("fdr_bh").all())
        self.assertEqual(set(result["identifier"]), {f"f{k}" for k in range(4)})

        with self.assertRaises(ValueError):
            dr.run_ancova(
                make(True), covariates=["age"], subject="subject", group="group"
            )

    def test_run_repeated_measurements_anova_unpaired_raises(self):
        """Subjects nested in groups are not repeated measures."""
        df = pd.DataFrame(
            {
                "subject": ["a", "a", "b", "b", "c", "c"],
                "group": ["A", "A", "B", "B", "C", "C"],
                "f0": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
            }
        )
        with self.assertRaises(ValueError):
            dr.run_repeated_measurements_anova(df, subject="subject", within="group")

    def test_permutation_qvalue_capped_at_one(self):
        from acore.multiple_testing import get_counts_permutation_fdr

        qvalue, rejected = get_counts_permutation_fdr(
            0.5, np.full(100, 0.1), pd.Series([0.5]), 1, 0.05
        )
        self.assertEqual(qvalue, 1.0)
        self.assertFalse(rejected)

    def test_run_ttest_permutations_unpaired_and_paired(self):
        """Unpaired: permutation FDR is used. Paired: warn and fall back."""
        rng = np.random.default_rng(1)

        def make(paired):
            return pd.DataFrame(
                [
                    {
                        "subject": f"s{i}" if paired else f"{g}{i}",
                        "group": g,
                        **{f"f{k}": rng.normal() for k in range(5)},
                    }
                    for g in "AB"
                    for i in range(6)
                ]
            )

        result = dr.run_ttest(make(False), "A", "B", subject="subject", permutations=20)
        self.assertTrue(result["correction"].str.startswith("permutation FDR").all())
        self.assertEqual(result["Method"].iloc[0], "Unpaired t-test")
        self.assertTrue((result["padj"] <= 1).all())

        with self.assertWarns(UserWarning):
            result = dr.run_ttest(
                make(True), "A", "B", subject="subject", permutations=20
            )
        self.assertTrue(result["correction"].eq("fdr_bh").all())
        self.assertEqual(result["Method"].iloc[0], "Paired t-test")

    def test_run_ttest_permutations_subsets_to_selected_conditions(self):
        """With more than two groups, the permutation null uses only the two
        selected conditions: same result as passing the pre-filtered frame."""
        rng = np.random.default_rng(2)
        df = pd.DataFrame(
            [
                {
                    "subject": f"{g}{i}",
                    "group": g,
                    # group C is far away, so including it would change the null
                    **{
                        f"f{k}": rng.normal(loc=10 if g == "C" else 0) for k in range(5)
                    },
                }
                for g in "ABC"
                for i in range(6)
            ]
        )
        df_ab = df[df["group"].isin(["A", "B"])]

        np.random.seed(0)  # sklearn.utils.shuffle uses the global numpy state
        result = dr.run_ttest(df, "A", "B", subject="subject", permutations=20)
        np.random.seed(0)
        expected = dr.run_ttest(df_ab, "A", "B", subject="subject", permutations=20)

        self.assertTrue(result["correction"].str.startswith("permutation FDR").all())
        pd.testing.assert_frame_equal(result, expected)

    def test_check_is_paired_nested_subjects(self):
        from acore.utils import check_is_paired

        nested = pd.DataFrame(
            {"subject": ["a", "a", "b", "b"], "group": ["A", "A", "B", "B"]}
        )
        crossed = pd.DataFrame(
            {"subject": ["a", "a", "b", "b"], "group": ["A", "B", "A", "B"]}
        )
        self.assertFalse(check_is_paired(nested, "subject", "group"))
        self.assertTrue(check_is_paired(crossed, "subject", "group"))

    def test_run_repeated_measurements_anova_drop_cols_none(self):
        """run_repeated_measurements_anova should not crash when drop_cols=None."""
        result = dr.run_repeated_measurements_anova(
            self.df_3groups,
            drop_cols=None,
            subject="subject",
            within="group",
        )
        self.assertIsInstance(result, pd.DataFrame)
        self.assertIn("identifier", result.columns)


if __name__ == "__main__":
    unittest.main()


def test_run_ttest_log2fc_is_the_mean_of_condition1_minus_the_mean_of_condition2():
    # Given two groups of four samples, whose means are 12 and 10
    data = pd.DataFrame(
        {
            "group": ["A"] * 4 + ["B"] * 4,
            "protein": [11.0, 12.0, 12.0, 13.0, 9.0, 10.0, 10.0, 11.0],
        }
    )

    # When A is compared with B, and B with A
    a_with_b = dr.run_ttest(
        data, condition1="A", condition2="B", subject=None, drop_cols=[]
    )
    b_with_a = dr.run_ttest(
        data, condition1="B", condition2="A", subject=None, drop_cols=[]
    )

    # Then log2FC is positive where condition1 is higher, and flips with the order
    assert a_with_b["log2FC"].iloc[0] == pytest.approx(2.0)
    assert b_with_a["log2FC"].iloc[0] == pytest.approx(-2.0)


def test_run_repeated_measurements_anova_runs_with_its_default_permutations():
    # Given 24 subjects measured at three visits
    rng = np.random.default_rng(0)
    visits = ["T0", "T1", "T2"]
    data = pd.DataFrame(
        {
            "subject": [f"P{number:02d}" for number in range(24) for _ in visits],
            "group": visits * 24,
            "protein": rng.normal(10.0, 1.0, size=72),
        }
    )

    # When it is run without choosing the number of permutations
    result = dr.run_repeated_measurements_anova(data, subject="subject", within="group")

    # Then it returns a row for the protein at each pair of visits, without the
    # permutation correction
    assert set(result["identifier"]) == {"protein"}
    assert len(result) == 3
    assert not result["correction"].str.contains("permutation").any()


@pytest.fixture
def cohort_of_two_arms():
    rng = np.random.default_rng(1)
    visits = ["T0", "T1", "T2"]
    subjects = [f"P{number:02d}" for number in range(24)]
    return pd.DataFrame(
        {
            "subject": [subject for subject in subjects for _ in visits],
            "group": visits * 24,
            "arm": [
                ("treated" if number % 2 else "placebo")
                for number in range(24)
                for _ in visits
            ],
            "protein": rng.normal(10.0, 1.0, size=72),
        }
    )


def test_run_mixed_anova_keeps_the_within_column_listed_in_drop_cols(
    cohort_of_two_arms,
):
    # Given a table whose visits are in the column 'group', listed in drop_cols too
    # When the mixed ANOVA is run on it
    with pytest.warns(UserWarning, match=r"drop_cols.*'group'.*within"):
        result = dr.run_mixed_anova(
            cohort_of_two_arms,
            subject="subject",
            within="group",
            between="arm",
            drop_cols=["group"],
        )

    # Then the column is kept, with a warning, and the analysis runs
    assert set(result["identifier"]) == {"protein"}


def test_run_repeated_measurements_anova_keeps_the_subject_column_listed_in_drop_cols(
    cohort_of_two_arms,
):
    # Given the subject column listed in drop_cols
    # When the repeated measures ANOVA is run on the table
    with pytest.warns(UserWarning, match=r"drop_cols.*'subject'.*subject"):
        result = dr.run_repeated_measurements_anova(
            cohort_of_two_arms.drop(columns=["arm"]),
            subject="subject",
            within="group",
            drop_cols=["subject"],
        )

    # Then the column is kept, with a warning, and the analysis runs
    assert set(result["identifier"]) == {"protein"}


@pytest.fixture
def two_factor_table():
    rng = np.random.default_rng(2)
    return pd.DataFrame(
        {
            "sample": [f"S{number}" for number in range(24)],
            "subject": [f"P{number:02d}" for number in range(24)],
            "genotype": (["WT"] * 6 + ["zwf"] * 6) * 2,
            "treatment": ["control"] * 12 + ["H2O2"] * 12,
            "protein": rng.normal(10.0, 1.0, size=24),
        }
    )


def test_run_two_way_anova_keeps_the_subject_and_factor_columns_listed_in_drop_cols(
    two_factor_table,
):
    # Given the subject and a factor column listed in drop_cols beside the sample names
    # When the two-way ANOVA is run
    with pytest.warns(UserWarning, match=r"drop_cols lists 'subject'"):
        anova, _residuals = dr.run_two_way_anova(
            two_factor_table,
            subject="subject",
            group=["genotype", "treatment"],
            drop_cols=["sample", "subject", "genotype"],
        )

    # Then they are kept, with a warning, and the interaction of the factors is tested
    assert any(":" in source for source in anova["source"])


def test_run_two_way_anova_names_a_missing_factor_column(two_factor_table):
    # Given a table without a 'dose' column
    # When it is named as a factor
    with pytest.raises(ValueError) as error:
        dr.run_two_way_anova(
            two_factor_table,
            subject="subject",
            group=["genotype", "dose"],
            drop_cols=["sample"],
        )

    # Then the message names the argument and lists the available columns
    assert "group=['dose']" in str(error.value)
    assert "Available columns:" in str(error.value)


# The wrappers give pingouin's numbers for pingouin's own documented examples
@pytest.mark.parametrize(
    "covariates, expected_f, expected_p",
    [(["Income"], 3.336, 0.032), (["Income", "BMI"], 3.233, 0.036)],
    ids=["Income", "Income and BMI"],
)
def test_run_ancova_keeps_numeric_covariates_as_numbers(
    covariates, expected_f, expected_p
):
    # Given pingouin's ANCOVA example, with a float and an int covariate
    data = pg.read_dataset("ancova")
    not_covariates = [
        column for column in ["Income", "BMI"] if column not in covariates
    ]

    # When the methods are compared, adjusting for the covariates
    result = dr.run_ancova(
        data, covariates=covariates, group="Method", drop_cols=not_covariates
    )

    # Then the F-statistic and p-value are pingouin's
    reference = pg.ancova(data=data, dv="Scores", covar=covariates, between="Method")
    assert reference.loc[0, "F"] == pytest.approx(expected_f, abs=1e-3)
    assert result["F-statistics"].iloc[0] == pytest.approx(expected_f, abs=1e-3)
    assert result["pvalue"].iloc[0] == pytest.approx(expected_p, abs=1e-3)


def test_run_repeated_measurements_anova_runs_a_paired_post_hoc_test():
    # Given pingouin's mixed ANOVA example, with three time points per subject
    data = pg.read_dataset("mixed_anova")

    # When the time points are compared as repeated measurements
    result = dr.run_repeated_measurements_anova(
        data, subject="Subject", within="Time", drop_cols=["Group"]
    )

    # Then the post-hoc t-tests are paired, as in pingouin's pairwise_tests
    result = result.set_index(["group1", "group2"])
    assert result["posthoc Paired"].all()
    t_statistics = result.loc[
        [("August", "January"), ("August", "June"), ("January", "June")],
        "posthoc T-Statistics",
    ]
    assert t_statistics.tolist() == pytest.approx([-1.740, -2.743, -1.024], abs=1e-3)


def test_run_anova_keeps_an_unpaired_post_hoc_test_when_a_subject_is_named():
    # Given three groups of different subjects
    rng = np.random.default_rng(3)
    data = pd.DataFrame(
        {
            "subject": [f"P{number:02d}" for number in range(12)],
            "group": ["A", "B", "C"] * 4,
            "protein": rng.normal(10.0, 1.0, size=12),
        }
    )

    # When the groups are compared with the subject column named
    result = dr.run_anova(data, subject="subject", drop_cols=["subject"])

    # Then the post-hoc t-tests stay unpaired
    assert not result["posthoc Paired"].any()


def test_run_repeated_measurements_anova_drops_incomplete_subjects_not_features():
    # Given pingouin's repeated measures example, with missing measurements
    data = pg.read_dataset("rm_anova")
    assert data["DesireToKill"].isna().any()

    # When the levels of disgustingness are compared
    result = dr.run_repeated_measurements_anova(
        data,
        subject="Subject",
        within="Disgustingness",
        drop_cols=["Gender", "Region", "Education", "Frighteningness"],
    )

    # Then the measurement is tested, with pingouin's F-statistic
    reference = pg.rm_anova(
        data=data, dv="DesireToKill", within="Disgustingness", subject="Subject"
    )
    assert reference.loc[0, "F"] == pytest.approx(12.044, abs=1e-3)
    assert set(result["identifier"]) == {"DesireToKill"}
    assert result["F-statistics"].iloc[0] == pytest.approx(12.044, abs=1e-3)


def test_run_two_way_anova_default_group():
    """The default ``group`` (a tuple) must work, as must any iterable."""
    rng = np.random.default_rng(0)
    df = pd.DataFrame(
        {
            "subject": [f"s{i}" for i in range(12)],
            "group": ["a", "b"] * 6,
            "secondary_group": ["x"] * 6 + ["y"] * 6,
            "P1": rng.normal(size=12),
            "P2": rng.normal(size=12),
        }
    )
    expected, _ = dr.run_two_way_anova(df)
    actual, _ = dr.run_two_way_anova(df, group=iter(["group", "secondary_group"]))
    pd.testing.assert_frame_equal(actual, expected)
