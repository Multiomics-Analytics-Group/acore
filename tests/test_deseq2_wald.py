"""Compare the scipy DESeq2 Wald test (acore.differential_regulation.deseq2) with pyDESeq2."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import acore.differential_regulation as dr
from acore.differential_regulation import deseq2
from acore.differential_regulation.deseq2 import run_deseq2_wald
from acore.types.differential_analysis import Deseq2Schema

pydeseq2_dds = pytest.importorskip("pydeseq2.dds")
pydeseq2_ds = pytest.importorskip("pydeseq2.ds")

DATA_DIR = Path(__file__).resolve().parents[1] / "example_data" / "PRJNA1158806"
COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
RTOL = 1e-6


def run_pydeseq2(counts, groups, condition1, condition2, shrink=False, **dds_kwargs):
    group = groups
    if shrink:
        # make condition2 the reference level (first category) of the design
        order = [condition2] + sorted(set(groups) - {condition2})
        group = pd.Categorical(groups, categories=order)
    metadata = pd.DataFrame({"group": group}, index=counts.index)
    dds = pydeseq2_dds.DeseqDataSet(
        counts=counts,
        metadata=metadata,
        design="~group",
        quiet=True,
        n_cpus=1,
        **dds_kwargs,
    )
    dds.deseq2()
    stats = pydeseq2_ds.DeseqStats(
        dds, contrast=["group", condition1, condition2], quiet=True, n_cpus=1
    )
    stats.summary()
    if shrink:
        stats.lfc_shrink(coeff=f"group[T.{condition1}]")
    return dds, stats.results_df


def run_ours(counts, groups, condition1, condition2, **kwargs):
    df = counts.assign(group=groups)
    res = run_deseq2_wald(df, condition1, condition2, **kwargs)
    return res.set_index("identifier").rename(columns={"log2FC": "log2FoldChange"})


def assert_same_results(ours, theirs, rtol=RTOL):
    assert list(ours.index) == list(theirs.index)
    for col in COLUMNS:
        a, b = ours[col].to_numpy(float), theirs[col].to_numpy(float)
        np.testing.assert_array_equal(
            np.isnan(a), np.isnan(b), err_msg=f"NaNs in {col}"
        )
        keep = ~np.isnan(a)
        np.testing.assert_allclose(a[keep], b[keep], rtol=rtol, atol=1e-12, err_msg=col)
    sig_ours = set(ours.index[ours["padj"] < 0.05])
    sig_theirs = set(theirs.index[theirs["padj"] < 0.05])
    assert sig_ours == sig_theirs


@pytest.mark.parametrize("prior_disp_var", [None, 0.25])
def test_dispersion_grid_fallback_matches_pydeseq2(monkeypatch, prior_disp_var):
    from scipy.optimize import OptimizeResult

    grid_search = pytest.importorskip("pydeseq2.grid_search")
    counts = np.array([10, 15, 20, 50, 60, 70])
    design = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]])
    mu = np.array([15, 15, 15, 60, 60, 60], dtype=float)
    alpha_hat, min_disp, max_disp = 0.5, 1e-8, 10.0
    expected = np.exp(
        grid_search.grid_fit_alpha(
            counts,
            design,
            mu,
            alpha_hat,
            min_disp,
            max_disp,
            prior_disp_var=prior_disp_var,
            prior_reg=prior_disp_var is not None,
        )
    )
    monkeypatch.setattr(
        deseq2, "minimize", lambda *args, **kwargs: OptimizeResult(success=False)
    )
    result, converged = deseq2.fit_alpha_mle(
        counts, design, mu, alpha_hat, min_disp, max_disp, prior_disp_var
    )
    assert not converged
    assert result == pytest.approx(expected, rel=1e-12)


@pytest.fixture(scope="module")
def course_data():
    counts_raw = pd.read_csv(DATA_DIR / "salmon.merged.gene_counts.tsv", sep="\t")
    meta = pd.read_csv(DATA_DIR / "metadata.tsv", sep="\t")
    samples = meta["sample"].astype(str).tolist()
    counts = (
        counts_raw.set_index("gene_id")[samples]
        .apply(pd.to_numeric, errors="coerce")
        .fillna(0)
        .round()
        .astype(int)
        .T
    )
    groups = meta.set_index("sample").loc[counts.index, "group"].astype(str)
    return counts, groups


def test_course_data_matches_pydeseq2(course_data):
    counts, groups = course_data
    _, theirs = run_pydeseq2(counts, groups, "treatment", "control")
    ours = run_ours(counts, groups, "treatment", "control")
    assert_same_results(ours, theirs)


@pytest.fixture(scope="module")
def synthetic_data():
    """3 groups x 8 replicates (enables Cook's refit), outliers and all-zero genes."""
    rng = np.random.default_rng(0)
    n_genes, n_rep = 300, 8
    groups = pd.Series(np.repeat(["A", "B", "C"], n_rep))
    base = rng.lognormal(mean=4, sigma=2, size=n_genes)
    lfc = np.zeros((3, n_genes))
    lfc[1, :40] = rng.normal(0, 2, 40)
    lfc[2, 20:60] = rng.normal(0, 2, 40)
    disp = 0.05 + 2 / base
    sf = rng.lognormal(0, 0.3, size=3 * n_rep)
    mu = sf[:, None] * base[None, :] * np.exp(np.repeat(lfc, n_rep, axis=0))
    counts = rng.negative_binomial(1 / disp, 1 / (1 + mu * disp))
    counts[:, -1] = 0  # all-zero gene
    counts[3, 100:110] *= 50  # outliers in a group with >= 7 replicates
    counts[:, -2] = 0
    counts[5, -2] = 500  # single-sample gene: becomes all-zero after replacement
    index = [f"s{i}" for i in range(counts.shape[0])]
    columns = [f"g{i}" for i in range(n_genes)]
    groups.index = index
    return pd.DataFrame(counts, index=index, columns=columns), groups


@pytest.mark.parametrize("refit_cooks", [True, False])
@pytest.mark.parametrize("condition1, condition2", [("B", "A"), ("C", "B")])
def test_synthetic_data_matches_pydeseq2(
    synthetic_data, refit_cooks, condition1, condition2
):
    counts, groups = synthetic_data
    dds, theirs = run_pydeseq2(
        counts, groups, condition1, condition2, refit_cooks=refit_cooks
    )
    if refit_cooks:
        assert dds.var["replaced"].sum() > 0, "synthetic data should trigger a refit"
    ours = run_ours(counts, groups, condition1, condition2, refit_cooks=refit_cooks)
    assert_same_results(ours, theirs)


def test_swapped_reference_matches_pydeseq2(course_data):
    """Reverse contrast: pyDESeq2 keeps 'control' as reference and negates the contrast."""
    counts, groups = course_data
    _, theirs = run_pydeseq2(counts, groups, "control", "treatment")
    ours = run_ours(counts, groups, "control", "treatment")
    assert_same_results(ours, theirs)


def test_course_data_shrinkage_matches_pydeseq2(course_data):
    counts, groups = course_data
    _, theirs = run_pydeseq2(counts, groups, "treatment", "control", shrink=True)
    ours = run_ours(counts, groups, "treatment", "control", shrink_lfc=True)
    assert_same_results(ours, theirs)
    unshrunk = run_ours(counts, groups, "treatment", "control")
    # shrinkage changes effect sizes only, never the test
    pd.testing.assert_series_equal(ours["padj"], unshrunk["padj"])
    # apeGLM is a MAP refit, not a per-gene factor: most (not all) LFCs move towards 0
    shrunk, mle = ours["log2FoldChange"].abs(), unshrunk["log2FoldChange"].abs()
    assert (shrunk <= mle + 1e-6).mean() > 0.9
    assert shrunk.sum() < 0.8 * mle.sum()


@pytest.mark.parametrize("condition1, condition2", [("B", "A"), ("A", "C")])
def test_synthetic_shrinkage_matches_pydeseq2(synthetic_data, condition1, condition2):
    counts, groups = synthetic_data
    _, theirs = run_pydeseq2(counts, groups, condition1, condition2, shrink=True)
    ours = run_ours(counts, groups, condition1, condition2, shrink_lfc=True)
    assert_same_results(ours, theirs)


def test_shrinkage_requires_condition2_as_reference(course_data):
    counts, groups = course_data
    with pytest.raises(ValueError, match="reference"):
        run_ours(
            counts,
            groups,
            "treatment",
            "control",
            shrink_lfc=True,
            reference="treatment",
        )


# public API: acore.differential_regulation.run_deseq2


@pytest.fixture(scope="module")
def course_df(course_data):
    """Course counts in the acore layout: samples as rows plus metadata columns."""
    counts, groups = course_data
    return counts.assign(group=groups, sample=counts.index, subject=range(len(groups)))


def test_run_deseq2_matches_pydeseq2(course_data, course_df):
    # Given the course counts with sample and subject columns
    counts, groups = course_data
    _, theirs = run_pydeseq2(counts, groups, "treatment", "control")

    # When run_deseq2 compares treatment with control
    result = dr.run_deseq2(
        course_df, "group", "treatment", "control", drop_cols=["sample", "subject"]
    )

    # Then the statistics are pyDESeq2's and the result follows the schema
    ours = result.set_index("identifier").rename(columns={"log2FC": "log2FoldChange"})
    assert_same_results(ours, theirs)
    Deseq2Schema.validate(result)
    assert (result["group1"] == "treatment").all()
    assert (result["group2"] == "control").all()
    assert result["Method"].eq("DESeq2 Wald test").all()
    np.testing.assert_array_equal(
        result["rejected"], (result["padj"] < 0.05).fillna(False)
    )


def test_run_deseq2_shrinkage_matches_pydeseq2(course_data, course_df):
    counts, groups = course_data
    _, theirs = run_pydeseq2(counts, groups, "treatment", "control", shrink=True)

    result = dr.run_deseq2(
        course_df,
        "group",
        "treatment",
        "control",
        drop_cols=["sample", "subject"],
        shrink_lfc=True,
    )

    ours = result.set_index("identifier").rename(columns={"log2FC": "log2FoldChange"})
    assert_same_results(ours, theirs)
    assert result["Method"].str.contains("apeGLM").all()


def test_run_deseq2_infers_two_conditions_in_sort_order(course_df):
    # Given a group column with exactly two groups
    # When no conditions are passed
    inferred = dr.run_deseq2(course_df, "group", drop_cols=["sample", "subject"])

    # Then the conditions are the groups in sort order: control vs. treatment
    explicit = dr.run_deseq2(
        course_df, "group", "control", "treatment", drop_cols=["sample", "subject"]
    )
    pd.testing.assert_frame_equal(inferred, explicit)


def test_run_deseq2_uses_a_custom_group_column(course_df):
    df = course_df.rename(columns={"group": "condition"})

    result = dr.run_deseq2(
        df, "condition", "treatment", "control", drop_cols=["sample", "subject"]
    )

    expected = dr.run_deseq2(
        course_df, "group", "treatment", "control", drop_cols=["sample", "subject"]
    )
    pd.testing.assert_frame_equal(result, expected)


def test_run_deseq2_needs_both_conditions(course_df):
    with pytest.raises(ValueError, match="both condition1 and condition2"):
        dr.run_deseq2(course_df, "group", "treatment", drop_cols=["sample", "subject"])


def test_run_deseq2_needs_conditions_for_more_than_two_groups(synthetic_data):
    counts, groups = synthetic_data
    with pytest.raises(ValueError, match="Found 3 groups"):
        dr.run_deseq2(counts.assign(group=groups), "group")


def test_run_deseq2_names_a_missing_group_column(course_df):
    with pytest.raises(ValueError, match="condition"):
        dr.run_deseq2(course_df, group="condition", drop_cols=["sample", "subject"])


def test_run_deseq2_rejects_non_count_columns(course_df):
    # Given a non-numeric column that was not dropped
    with pytest.raises(ValueError, match="raw counts.*sample"):
        dr.run_deseq2(course_df, "group", drop_cols=["subject"])


def test_run_deseq2_rejects_estimated_counts(course_df):
    # Given unrounded estimated counts, as salmon reports them
    df = course_df.drop(columns=["sample", "subject"])
    gene = df.columns[0]
    df[gene] = df[gene] + 0.5

    with pytest.raises(ValueError, match="round estimated counts"):
        dr.run_deseq2(df, "group")


def test_run_deseq2_compares_two_of_three_groups(synthetic_data):
    # Given three groups, all of them used for the dispersion fit
    counts, groups = synthetic_data
    df = counts.assign(group=groups)

    result = dr.run_deseq2(df, "group", "C", "B")

    # Then the result is the reference port's for that contrast
    expected = run_deseq2_wald(df, "C", "B")
    pd.testing.assert_frame_equal(result, expected, check_dtype=False)
    Deseq2Schema.validate(result)


def test_run_deseq2_keeps_minus_log10_pvalue_finite(course_df):
    # Given a gene whose p-value underflows to 0 (Wald statistic of about -40)
    result = dr.run_deseq2(
        course_df, "group", "treatment", "control", drop_cols=["sample", "subject"]
    )
    assert (result["pvalue"] == 0).any()

    # Then -log10 pvalue is capped instead of infinite
    minus_log10 = result["-log10 pvalue"].dropna()
    assert np.isfinite(minus_log10).all()
    assert minus_log10.max() == pytest.approx(-np.log10(np.finfo(float).tiny))


# size factors, normalized counts and VST (acore.differential_regulation.deseq2)


def pydeseq2_vst(counts, groups, use_design, fit_type="parametric"):
    dds = pydeseq2_dds.DeseqDataSet(
        counts=counts,
        metadata=pd.DataFrame({"group": groups}, index=counts.index),
        design="~group",
        quiet=True,
        n_cpus=1,
    )
    dds.vst(use_design=use_design, fit_type=fit_type)
    return dds


def test_size_factors_and_normalized_counts_match_pydeseq2(course_data):
    counts, groups = course_data
    dds = pydeseq2_vst(counts, groups, use_design=False)

    size_factors = deseq2.estimate_size_factors(counts)
    normalized = deseq2.normalize_counts(counts)

    np.testing.assert_allclose(size_factors, dds.obs["size_factors"], rtol=RTOL)
    np.testing.assert_allclose(normalized, dds.layers["normed_counts"], rtol=RTOL)
    assert list(normalized.columns) == list(counts.columns)


@pytest.mark.parametrize("use_design", [False, True])
def test_vst_matches_pydeseq2(course_data, use_design):
    counts, groups = course_data
    dds = pydeseq2_vst(counts, groups, use_design=use_design)

    vst = deseq2.variance_stabilizing_transformation(
        counts, group=groups if use_design else None
    )

    np.testing.assert_allclose(vst, dds.layers["vst_counts"], rtol=RTOL)
    assert vst.index.equals(counts.index) and vst.columns.equals(counts.columns)


def test_vst_with_mean_trend_matches_pydeseq2(synthetic_data):
    counts, groups = synthetic_data
    dds = pydeseq2_vst(counts, groups, use_design=False, fit_type="mean")

    vst = deseq2.variance_stabilizing_transformation(counts, fit_type="mean")

    np.testing.assert_allclose(vst, dds.layers["vst_counts"], rtol=RTOL)
