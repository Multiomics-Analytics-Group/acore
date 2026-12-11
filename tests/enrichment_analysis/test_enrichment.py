import unittest

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import acore.enrichment_analysis as ea


class TestRunFisher(unittest.TestCase):
    def test_run_fisher(self):
        group1 = [10, 5]
        group2 = [8, 12]
        alternative = "two-sided"

        expected_odds, expected_pvalue = stats.fisher_exact(
            [[10, 5], [8, 12]], alternative
        )

        result = ea.run_fisher(group1, group2, alternative=alternative)

        self.assertEqual(result[0], expected_odds)
        self.assertEqual(result[1], expected_pvalue)


class TestRunKolmogorovSmirnov(unittest.TestCase):
    def test_run_kolmogorov_smirnov(self):
        dist1 = [1, 2, 3, 4, 5]
        dist2 = [1, 2, 3, 4, 6]
        alternative = "two-sided"

        expected_result = stats.ks_2samp(
            dist1, dist2, alternative=alternative, mode="auto"
        )

        result = ea.run_kolmogorov_smirnov(dist1, dist2, alternative=alternative)

        self.assertEqual(result[0], expected_result.statistic)
        self.assertEqual(result[1], expected_result.pvalue)


def test_run_regulation_enrichment():
    """Integration test for run_regulation_enrichment. Indirectly tests
    run_enrichment from enrichment_analysis module."""
    annotation = {
        "annotation": ["path1", "path1", "path1", "path2", "path2", "path3", "path3"],
        "identifier": ["gene1", "gene2", "gene3", "gene1", "gene5", "gene6", "gene9"],
        "source": ["GO", "GO", "GO", "GO_P", "GO_P", "GO_P", "GO_P"],
    }
    annotation = pd.DataFrame(annotation)
    regulation_res = {
        "identifier": ["gene1", "gene2", "gene3", "gene4", "gene5", "gene6"],
        "rejected": [True, True, False, False, True, True],
    }
    regulation_res = pd.DataFrame(regulation_res)

    actual = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
    )

    expected = pd.DataFrame(
        {
            "terms": ["path1", "path2", "path3"],
            "identifiers": ["gene1,gene2", "gene1,gene5", "gene6"],
            "foreground": [2, 2, 1],
            "background": [1, 0, 0],
            "foreground_pop": [4, 4, 4],
            "background_pop": [6, 6, 6],
            "odds_ratio": [1.0, np.inf, np.inf],
            "odds_ratio_lower": [
                0.017442446667210003,
                0.1351031074648366,
                0.0263157894736843,
            ],
            "pvalue": [0.7999999999999999, 0.4, 0.6666666666666667],
            "padj": [0.7999999999999999, 0.7999999999999999, 0.7999999999999999],
            "rejected": [False, False, False],
        }
    ).convert_dtypes(convert_boolean=False)

    pd.testing.assert_frame_equal(actual, expected)


def test_run_regulation_enrichment_pep():
    """Integration test for run_regulation_enrichment on peptides level data.
    Indirectly tests run_enrichment from enrichment_analysis module."""
    annotation = {
        # annotations from UNIPROT on protein level have to be exploded to peptides
        # e.g. by matching the gene identifiers to the differential analysis
        "annotation": [
            "path1",
            "path1",
            "path1",
            "path1",
            "path2",
            "path2",
            "path3",
            "path3",
        ],
        "identifier": [
            "gene1_pep1",
            "gene2_pep1",
            "gene2_pep2",
            "gene3_pep1",
            "gene1_pep3",
            "gene5_pep1",
            "gene6_pep1",
            "gene9_pep1",
        ],
        "gene": [
            "gene1",
            "gene2",
            "gene2",  # duplicated for pathway 1
            "gene3",
            "gene1",
            "gene5",
            "gene6",
            "gene9",
        ],
        "source": ["GO", "GO", "GO", "GO", "GO_P", "GO_P", "GO_P", "GO_P"],
    }
    annotation = pd.DataFrame(annotation)
    regulation_res = {
        # one peptide in forground, one in background for gene2
        "identifier": [
            "gene1_pep1",
            "gene2_pep1",
            "gene2_pep2",
            "gene3_pep1",
            "gene1_pep3",
            "gene5_pep1",
            "gene6_pep1",
            "gene9_pep1",
        ],
        "rejected": [True, True, False, True, False, False, True, True],
    }
    regulation_res = pd.DataFrame(regulation_res)

    actual = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
    ).reset_index(drop=True)

    expected = pd.DataFrame(
        {
            "terms": ["path1", "path3"],  # path2 has no peptides in foreground
            "identifiers": [
                # forground peptides concatenated by comma
                "gene1_pep1,gene2_pep1,gene3_pep1",
                "gene6_pep1,gene9_pep1",
            ],
            "foreground": [3, 2],
            "background": [1, 0],
            "foreground_pop": [5, 5],
            "background_pop": [8, 8],
            "odds_ratio": [3.0, np.inf],
            "odds_ratio_lower": [0.12203188989675505, 0.17118414480254993],
            "pvalue": [0.5, 0.35714285714285715],
            "padj": [0.5, 0.5],
            "rejected": [False, False],
        }
    ).convert_dtypes(convert_boolean=False)
    pd.testing.assert_frame_equal(actual, expected)


def test_run_up_down_regulation_enrichment_large():
    reg_df = pd.DataFrame.from_dict(
        {
            "leading_protein": {
                0: "prot1",
                1: "prot1",
                2: "prot1",
                3: "prot1",
                4: "prot1",
                5: "prot1",
                6: "prot2",
                7: "prot2",
                8: "prot2",
                9: "prot2",
                10: "prot2",
                11: "prot2",
                12: "prot2",
                13: "prot3",
                14: "prot3",
                15: "prot3",
                16: "prot3",
                17: "prot3",
                18: "prot3",
            },
            "padj": {
                0: 0.07880597878376583,
                1: 0.05990102335987204,
                2: 0.04416869805802626,
                3: 0.02462350123927702,
                4: 0.04416869805802626,
                5: 0.3168274635257489,
                6: 0.14417390797088134,
                7: 0.18583494940817125,
                8: 0.15951739880605717,
                9: 0.010309966852553444,
                10: 0.7131015411321412,
                11: 0.3745206530801302,
                12: 0.4850070137907755,
                13: 0.1022458686972483,
                14: 0.08669167880093272,
                15: 0.406777908314452,
                16: 0.35251153228723875,
                17: 0.02668745279847266,
                18: 0.01685484894274798,
            },
            "log2FC": {
                0: 1.5332710592773324,
                1: 3.0236567380723844,
                2: 2.911955797241669,
                3: 4.150443014180416,
                4: 3.5324234756094217,
                5: 1.2368642314001477,
                6: -2.2585678954343216,
                7: -8.54965231217265,
                8: 2.3163401651964417,
                9: 2.548886849610412,
                10: 10.897935053458644,
                11: -1.7617072017167672,
                12: -0.9393657125286836,
                13: -3.2248710758791166,
                14: 1.2705583236213729,
                15: 0.5485793599314555,
                16: -1.826508586620303,
                17: -1.180310353128581,
                18: -2.625593343445475,
            },
            "rejected": {
                0: False,
                1: False,
                2: True,
                3: True,
                4: True,
                5: False,
                6: False,
                7: False,
                8: False,
                9: True,
                10: False,
                11: False,
                12: False,
                13: False,
                14: False,
                15: False,
                16: False,
                17: True,
                18: True,
            },
            "group1": {
                0: "timepoint1",
                1: "timepoint1",
                2: "timepoint1",
                3: "timepoint1",
                4: "timepoint1",
                5: "timepoint1",
                6: "timepoint1",
                7: "timepoint1",
                8: "timepoint1",
                9: "timepoint1",
                10: "timepoint1",
                11: "timepoint1",
                12: "timepoint1",
                13: "timepoint1",
                14: "timepoint1",
                15: "timepoint1",
                16: "timepoint1",
                17: "timepoint1",
                18: "timepoint1",
            },
            "group2": {
                0: "timepoint2",
                1: "timepoint2",
                2: "timepoint2",
                3: "timepoint2",
                4: "timepoint2",
                5: "timepoint2",
                6: "timepoint2",
                7: "timepoint2",
                8: "timepoint2",
                9: "timepoint2",
                10: "timepoint2",
                11: "timepoint2",
                12: "timepoint2",
                13: "timepoint2",
                14: "timepoint2",
                15: "timepoint2",
                16: "timepoint2",
                17: "timepoint2",
                18: "timepoint2",
            },
            "identifier": {
                0: "prot1_pep1",
                1: "prot1_pep2",
                2: "prot1_pep3",
                3: "prot1_pep4",
                4: "prot1_pep5",
                5: "prot1_pep6",
                6: "prot2_pep1",
                7: "prot2_pep2",
                8: "prot2_pep3",
                9: "prot2_pep4",
                10: "prot2_pep5",
                11: "prot2_pep6",
                12: "prot2_pep7",
                13: "prot3_pep1",
                14: "prot3_pep2",
                15: "prot3_pep3",
                16: "prot3_pep4",
                17: "prot3_pep5",
                18: "prot3_pep6",
            },
        }
    )

    annotations = {
        "identifier": {
            0: "prot1",
            1: "prot1",
            2: "prot1",
            3: "prot1",
            4: "prot1",
            5: "prot2",
            6: "prot2",
            7: "prot2",
            8: "prot2",
            9: "prot2",
            10: "prot3",
            11: "prot3",
            12: "prot3",
            13: "prot3",
            14: "prot3",
            15: "prot3",
        },
        "source": {
            0: "Gene Ontology (biological process)",
            1: "Gene Ontology (cellular component)",
            2: "Catalytic activity",
            3: "Gene Ontology (biological process)",
            4: "Gene Ontology (biological process)",
            5: "Gene Ontology (biological process)",
            6: "Gene Ontology (cellular component)",
            7: "Catalytic activity",
            8: "Gene Ontology (biological process)",
            9: "Gene Ontology (biological process)",
            10: "Gene Ontology (biological process)",
            11: "Gene Ontology (cellular component)",
            12: "pH dependence",
            13: "Activity regulation",
            14: "Catalytic activity",
            15: "Gene Ontology (biological process)",
        },
        "annotation": {
            0: "pathway1",
            1: "pathway2",
            2: "pathway3",
            3: "pathway4",
            4: "pathway5",
            5: "pathway6",
            6: "pathway7",
            7: "pathway8",
            8: "pathway9",
            9: "pathway10",
            10: "pathway8",
            11: "pathway12",
            12: "pathway13",
            13: "pathway14",
            14: "pathway15",
            15: "pathway1",
        },
    }

    annotations = pd.DataFrame.from_dict(annotations)

    annotations_extended = reg_df[["leading_protein", "identifier"]].join(
        annotations.set_index("identifier"), on="leading_protein"
    )
    annotations_extended

    actual = (
        (
            ea.run_up_down_regulation_enrichment(
                regulation_data=reg_df,
                annotation=annotations_extended,
                identifier="identifier",
                pval_col="padj",
                min_detected_in_set=1,  # ! default is 2, so more conservative
                lfc_cutoff=0.1,  # ! the default is 1
            )
            .reset_index(drop=True)
            .convert_dtypes()
        )
        .sort_values(by=["pvalue", "terms"])
        .reset_index(drop=True)
    )
    expected = (
        pd.DataFrame.from_dict(
            {
                "terms": [
                    "pathway2",
                    "pathway3",
                    "pathway4",
                    "pathway5",
                    "pathway8",
                    "pathway1",
                    "pathway10",
                    "pathway6",
                    "pathway7",
                    "pathway9",
                    "pathway12",
                    "pathway13",
                    "pathway14",
                    "pathway15",
                    "pathway1",
                    "pathway8",
                ],
                "identifiers": [
                    "prot1_pep3,prot1_pep4,prot1_pep5",
                    "prot1_pep3,prot1_pep4,prot1_pep5",
                    "prot1_pep3,prot1_pep4,prot1_pep5",
                    "prot1_pep3,prot1_pep4,prot1_pep5",
                    "prot2_pep4",
                    "prot1_pep3,prot1_pep4,prot1_pep5",
                    "prot2_pep4",
                    "prot2_pep4",
                    "prot2_pep4",
                    "prot2_pep4",
                    "prot3_pep5,prot3_pep6",
                    "prot3_pep5,prot3_pep6",
                    "prot3_pep5,prot3_pep6",
                    "prot3_pep5,prot3_pep6",
                    "prot3_pep5,prot3_pep6",
                    "prot3_pep5,prot3_pep6",
                ],
                "foreground": [3, 3, 3, 3, 1, 3, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2],
                "background": [3, 3, 3, 3, 12, 9, 6, 6, 6, 6, 4, 4, 4, 4, 10, 11],
                "foreground_pop": [4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 2, 2, 2, 2, 2, 2],
                "background_pop": [
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                    19,
                ],
                "odds_ratio": [
                    12.0,
                    12.0,
                    12.0,
                    12.0,
                    0.08333333333333333,
                    2.0,
                    0.5,
                    0.5,
                    0.5,
                    0.5,
                    np.inf,
                    np.inf,
                    np.inf,
                    np.inf,
                    np.inf,
                    np.inf,
                ],
                "odds_ratio_lower": [
                    0.8279673013781266,
                    0.8279673013781266,
                    0.8279673013781266,
                    0.8279673013781266,
                    0.0029958709673793982,
                    0.16711572909436434,
                    0.01666604756677072,
                    0.01666604756677072,
                    0.01666604756677072,
                    0.01666604756677072,
                    0.6775915595385815,
                    0.6775915595385815,
                    0.6775915595385815,
                    0.6775915595385815,
                    0.16716473726984687,
                    0.1303060691420347,
                ],
                "pvalue": [
                    0.07094943240454077,
                    0.07094943240454077,
                    0.07094943240454077,
                    0.07094943240454077,
                    0.9961300309597523,
                    0.5250257997936016,
                    0.8722910216718266,
                    0.8722910216718266,
                    0.8722910216718266,
                    0.8722910216718266,
                    0.08771929824561403,
                    0.08771929824561403,
                    0.08771929824561403,
                    0.08771929824561403,
                    0.3859649122807018,
                    0.45614035087719307,
                ],
                "padj": [
                    0.17737358101135192,
                    0.17737358101135192,
                    0.17737358101135192,
                    0.17737358101135192,
                    0.9961300309597523,
                    0.9692122463020295,
                    0.9692122463020295,
                    0.9692122463020295,
                    0.9692122463020295,
                    0.9692122463020295,
                    0.13157894736842105,
                    0.13157894736842105,
                    0.13157894736842105,
                    0.13157894736842105,
                    0.45614035087719307,
                    0.45614035087719307,
                ],
                "rejected": [
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                    False,
                ],
                "direction": [
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint1",
                    "upregulated in timepoint2",
                    "upregulated in timepoint2",
                    "upregulated in timepoint2",
                    "upregulated in timepoint2",
                    "upregulated in timepoint2",
                    "upregulated in timepoint2",
                ],
                "comparison": [
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                    "timepoint1~timepoint2",
                ],
            }
        )
        .convert_dtypes()
        .sort_values(by=["pvalue", "terms"])
        .reset_index(drop=True)
    )
    pd.testing.assert_frame_equal(actual, expected)


def test_run_regulation_enrichment_with_duplicates():
    """Integration test for run_regulation_enrichment. Indirectly tests
    run_enrichment from enrichment_analysis module.

    should throw an error if unique identifier is enforced.
    """
    annotation = {
        "annotation": [
            "path1",
            "path1",
            "path1",
            "path2",
            "path2",  # e.g. protein 5 has two peptides associated
            "path2",  # e.g. protein 5 has two peptides associated
            "path3",
            "path3",
        ],
        "identifier": [
            "protein1",
            "protein2",
            "protein3",
            "protein1",
            "protein5",  # duplicated pep for protein identifier
            "protein5",  # duplicated pep for protein identifier
            "protein6",
            "protein9",
        ],
        "source": ["GO", "GO", "GO", "GO_P", "GO_P", "GO_P", "GO_P", "GO_P"],
    }
    annotation = pd.DataFrame(annotation)
    regulation_res = {
        "identifier": [
            "protein1",
            "protein2",
            "protein3",
            "protein4",
            "protein5",
            "protein5",
            "protein6",
        ],
        "rejected": [True, True, False, False, True, True, True],
    }
    regulation_res = pd.DataFrame(regulation_res)

    with pytest.raises(ValueError):
        _ = ea.run_regulation_enrichment(
            regulation_data=regulation_res,
            annotation=annotation,
            min_detected_in_set=1,
        )


# ---------------------------------------------------------------------------
# Tests for eFDR integration
# ---------------------------------------------------------------------------


def _make_enrichment_fixtures():
    """Return annotation and regulation DataFrames for eFDR tests."""
    annotation = pd.DataFrame(
        {
            "annotation": [
                "path1",
                "path1",
                "path1",
                "path2",
                "path2",
                "path3",
                "path3",
            ],
            "identifier": [
                "gene1",
                "gene2",
                "gene3",
                "gene1",
                "gene5",
                "gene6",
                "gene9",
            ],
            "source": ["GO", "GO", "GO", "GO_P", "GO_P", "GO_P", "GO_P"],
        }
    )
    regulation_res = pd.DataFrame(
        {
            "identifier": ["gene1", "gene2", "gene3", "gene4", "gene5", "gene6"],
            "rejected": [True, True, False, False, True, True],
        }
    )
    return annotation, regulation_res


def test_run_enrichment_efdr_raises_without_permutations():
    """run_enrichment with correction='efdr' and permutations=0 should raise."""
    annotation, regulation_res = _make_enrichment_fixtures()
    with pytest.raises(ValueError, match="permutations"):
        ea.run_regulation_enrichment(
            regulation_data=regulation_res,
            annotation=annotation,
            min_detected_in_set=1,
            correction="efdr",
            permutations=0,
        )


def test_run_enrichment_efdr_returns_dataframe():
    """run_regulation_enrichment with correction='efdr' should return a DataFrame
    with the same columns as the standard correction."""
    annotation, regulation_res = _make_enrichment_fixtures()
    result = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=20,
    )
    expected_cols = {
        "terms",
        "identifiers",
        "foreground",
        "background",
        "foreground_pop",
        "background_pop",
        "odds_ratio",
        "odds_ratio_lower",
        "pvalue",
        "padj",
        "rejected",
    }
    assert expected_cols.issubset(set(result.columns))
    assert len(result) > 0


def test_run_enrichment_efdr_padj_in_unit_interval():
    """eFDR-corrected adjusted p-values (padj) must lie in [0, 1]."""
    annotation, regulation_res = _make_enrichment_fixtures()
    result = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=20,
    )
    assert (result["padj"] >= 0.0).all() and (result["padj"] <= 1.0).all()


def test_run_enrichment_efdr_monotone_padj():
    """After sorting by pvalue, padj must be non-decreasing (monotonicity)."""
    annotation, regulation_res = _make_enrichment_fixtures()
    result = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=50,
    )
    result_sorted = result.sort_values("pvalue")
    padj = result_sorted["padj"].to_numpy()
    assert np.all(np.diff(padj) >= -1e-12), (
        f"padj is not monotonically non-decreasing: {padj}"
    )


def test_run_enrichment_efdr_shared_features_across_terms():
    """Permutations are done on features, not annotation rows. Features annotated
    with many terms must not lead to invalid Fisher tables."""
    n_features = 20
    features = [f"gene{i}" for i in range(n_features)]
    annotation = pd.DataFrame(
        {
            "annotation": [f"path{i % 5}" for i in range(n_features)]
            + [f"other{i % 4}" for i in range(n_features)],
            "identifier": features + features,
        }
    )
    regulation_res = pd.DataFrame(
        {"identifier": features, "rejected": [i < 3 for i in range(n_features)]}
    )
    result = ea.run_regulation_enrichment(
        regulation_data=regulation_res,
        annotation=annotation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=30,
    )
    assert len(result) > 0
    assert (result["padj"].between(0.0, 1.0)).all()


def _make_planted_enrichment(n_features=600, n_terms=20, n_foreground=40, seed=0):
    """Random annotation with two terms enriched in the foreground."""
    rng = np.random.default_rng(seed)
    features = np.array([f"gene{i}" for i in range(n_features)])
    members = {
        f"term{t}": rng.choice(features, size=rng.integers(5, 40), replace=False)
        for t in range(n_terms)
    }
    foreground = set(rng.choice(features, size=n_foreground - 12, replace=False))
    foreground |= set(members["term0"][:7]) | set(members["term1"][:5])
    annotation = pd.DataFrame(
        [(term, g) for term, genes in members.items() for g in genes],
        columns=["annotation", "identifier"],
    )
    regulation = pd.DataFrame(
        {"identifier": features, "rejected": [g in foreground for g in features]}
    )
    return annotation, regulation, members


def test_run_enrichment_efdr_seed_reproducible():
    annotation, regulation, _ = _make_planted_enrichment()
    kwargs = dict(
        regulation_data=regulation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=200,
    )
    first = ea.run_regulation_enrichment(annotation=annotation.copy(), seed=3, **kwargs)
    second = ea.run_regulation_enrichment(
        annotation=annotation.copy(), seed=3, **kwargs
    )
    other = ea.run_regulation_enrichment(annotation=annotation.copy(), seed=4, **kwargs)
    pd.testing.assert_frame_equal(first, second)
    assert not np.allclose(first["padj"], other["padj"])


def test_run_enrichment_tests_overrepresentation():
    """One-sided test reproduces the hypergeometric overrepresentation p-value."""
    from scipy import stats

    annotation, regulation, members = _make_planted_enrichment()
    result = ea.run_regulation_enrichment(
        regulation_data=regulation,
        annotation=annotation,
        min_detected_in_set=1,
    ).set_index("terms")
    n_total, n_fg = len(regulation), int(regulation["rejected"].sum())
    for term, row in result.iterrows():
        expected = stats.hypergeom.sf(
            row["foreground"] - 1, n_total, len(members[term]), n_fg
        )
        assert row["pvalue"] == pytest.approx(expected)


def test_run_enrichment_efdr_matches_mulea_algorithm():
    """Compare to an independent implementation of the eFDR of the mulea R package
    (Turek et al. 2024): random foreground of the same size drawn from all
    background features, all terms tested in every permutation, one-sided test,
    eFDR = expected number of hits / observed number of hits at the p-value."""
    from scipy import stats

    annotation, regulation, members = _make_planted_enrichment()
    n_total, n_fg = len(regulation), int(regulation["rejected"].sum())
    terms = list(members)
    sizes = np.array([len(members[t]) for t in terms])
    index = {g: i for i, g in enumerate(regulation["identifier"])}
    membership = np.zeros((n_total, len(terms)), dtype=int)
    for j, term in enumerate(terms):
        membership[[index[g] for g in members[term]], j] = 1

    def hypergeom_p(counts):
        return stats.hypergeom.sf(counts - 1, n_total, sizes, n_fg)

    observed_counts = membership[regulation["rejected"].to_numpy()].sum(axis=0)
    observed = hypergeom_p(observed_counts)
    rng = np.random.default_rng(0)
    n_perm = 2000
    permuted = np.concatenate(
        [
            hypergeom_p(membership[rng.choice(n_total, n_fg, replace=False)].sum(0))
            for _ in range(n_perm)
        ]
    )
    r_exp = np.array([(permuted <= p).sum() / n_perm for p in observed])
    r_obs = np.array([(observed <= p).sum() for p in observed])
    reference = pd.Series(np.minimum(r_exp / r_obs, 1.0), index=terms)

    result = ea.run_regulation_enrichment(
        regulation_data=regulation,
        annotation=annotation,
        min_detected_in_set=1,
        correction="efdr",
        permutations=n_perm,
        seed=1,
    ).set_index("terms")
    common = result.index
    assert {"term0", "term1"} <= set(common)
    top = reference[common].sort_values().index[:3]
    np.testing.assert_allclose(
        result.loc[top, "padj"], reference[top], atol=0.02, rtol=0.25
    )
    assert set(result.index[result["rejected"].astype(bool)]) == set(
        reference.index[reference <= 0.05]
    ) & set(common)


def test_run_up_down_regulation_enrichment_efdr_whole_number_padj():
    """eFDR values of exactly 0 or 1 are valid and must not break the schema."""
    annotation, _, members = _make_planted_enrichment()
    features = [f"gene{i}" for i in range(600)]
    up = set(list(members["term0"])[:2])
    regulation = pd.DataFrame(
        {
            "identifier": features,
            "group1": "a",
            "group2": "b",
            "padj": np.where(pd.Series(features).isin(up), 0.01, 0.9),
            "log2FC": np.where(pd.Series(features).isin(up), 2.0, 0.0),
        }
    )
    result = ea.run_up_down_regulation_enrichment(
        regulation_data=regulation,
        annotation=annotation,
        pval_col="padj",
        min_detected_in_set=1,
        correction="efdr",
        permutations=50,
        seed=0,
    )
    assert result["padj"].between(0, 1).all()
    assert (result["padj"] == 0).any()


def test_run_gsea_basic():
    """Integration test for run_gsea: checks that the function returns
    a DataFrame with the expected columns and one row per gene set."""
    regulation_data = pd.DataFrame(
        {
            "identifier": ["gene1", "gene2", "gene3", "gene4", "gene5", "gene6"],
            "log2FC": [3.0, 2.5, 1.0, -1.0, -2.5, -3.0],
        }
    )
    annotation = pd.DataFrame(
        {
            "annotation": ["path1", "path1", "path1", "path2", "path2", "path2"],
            "identifier": ["gene1", "gene2", "gene3", "gene4", "gene5", "gene6"],
        }
    )

    result = ea.run_gsea(
        regulation_data=regulation_data,
        annotation=annotation,
        identifier="identifier",
        ranking_col="log2FC",
        annotation_col="annotation",
        identifier_col="identifier",
        min_size=2,
        permutation_num=10,
        seed=42,
    )

    assert isinstance(result, pd.DataFrame)
    assert not result.empty
    expected_cols = {"Term", "ES", "NES", "NOM p-val", "FDR q-val", "Lead_genes"}
    assert expected_cols.issubset(result.columns)
    assert "rejected" in result.columns
    fdr = result["FDR q-val"].astype(float)
    assert (result["rejected"] == (fdr <= 0.05)).all()
    assert set(result["Term"]) == {"path1", "path2"}
    # path1 genes are up-regulated -> positive NES
    nes_path1 = result.loc[result["Term"] == "path1", "NES"].iloc[0]
    nes_path2 = result.loc[result["Term"] == "path2", "NES"].iloc[0]
    assert nes_path1 > 0, "path1 (up-regulated genes) should have a positive NES"
    assert nes_path2 < 0, "path2 (down-regulated genes) should have a negative NES"


def test_run_gsea_raises_on_empty_data():
    """run_gsea should raise ValueError when regulation_data is empty."""
    with pytest.raises(ValueError, match="regulation_data is empty"):
        ea.run_gsea(
            regulation_data=pd.DataFrame(),
            annotation=pd.DataFrame({"annotation": [], "identifier": []}),
        )


def test_run_gsea_raises_on_missing_identifier_col():
    """run_gsea should raise ValueError when identifier column is missing."""
    regulation_data = pd.DataFrame({"gene": ["g1"], "log2FC": [1.0]})
    annotation = pd.DataFrame({"annotation": ["path1"], "identifier": ["g1"]})
    with pytest.raises(ValueError, match="identifier"):
        ea.run_gsea(
            regulation_data=regulation_data,
            annotation=annotation,
            identifier="identifier",  # not a column in regulation_data
        )


def test_run_gsea_raises_on_duplicate_identifiers():
    """run_gsea should raise ValueError when identifier column has duplicates."""
    regulation_data = pd.DataFrame(
        {"identifier": ["gene1", "gene1"], "log2FC": [1.0, 2.0]}
    )
    annotation = pd.DataFrame({"annotation": ["path1"], "identifier": ["gene1"]})
    with pytest.raises(ValueError, match="duplicate"):
        ea.run_gsea(
            regulation_data=regulation_data,
            annotation=annotation,
        )


def test_enrichment_efdr_matches_pooled_reference():
    """The same tail and eligibility rules apply to observed and permuted terms."""
    from acore.enrichment_analysis.permutations_enrichment import (
        _compute_efdr_for_enrichment,
    )
    from acore.multiple_testing import compute_efdr

    data = pd.DataFrame(
        {
            "identifier": ["g0", "g1", "g2", "g3", "g1", "g4"],
            "annotation": ["a", "a", "a", "b", "b", "b"],
        }
    )
    observed = [0.05, 0.3, 1.0]
    rng = np.random.default_rng(3)
    pooled = []
    for _ in range(30):
        drawn = set(rng.choice(8, 3, replace=False))
        pvalues = []
        for members in ({0, 1, 2}, {1, 3, 4}):
            n_fg = len(members & drawn)
            p = stats.fisher_exact(
                [[n_fg, 3 - n_fg], [3 - n_fg, 2 + n_fg]], alternative="greater"
            ).pvalue
            pvalues.append(1.0 if n_fg < 2 else p)
        pooled.append(pvalues)
    expected = compute_efdr(observed, pooled)
    actual = _compute_efdr_for_enrichment(
        data,
        observed,
        foreground_pop=3,
        background_pop=8,
        min_detected_in_set=2,
        annotation_col="annotation",
        identifier_col="identifier",
        permutations=30,
        alpha=0.05,
        seed=3,
    )
    np.testing.assert_array_equal(actual[0], expected[0])
    np.testing.assert_allclose(actual[1], expected[1])


def test_run_enrichment_greater_keeps_foreground_cutoff():
    data = pd.DataFrame(
        {
            "annotation": ["absent", "rare", "common", "common"],
            "identifier": ["g0", "g1", "g1", "g2"],
            "group": ["bg", "fg", "fg", "fg"],
        }
    )
    result = ea.run_enrichment(data, "fg", "bg", 2, 3)
    assert result["terms"].tolist() == ["common"]


@pytest.mark.parametrize("alternative", ["less", "two-sided"])
def test_run_enrichment_does_not_accept_other_alternatives(alternative):
    with pytest.raises(TypeError, match="alternative"):
        ea.run_enrichment(pd.DataFrame(), "fg", "bg", 2, 3, alternative=alternative)


# run_fisher takes tables larger than 2x2, which scipy tests only two-sided
def test_run_fisher_tests_a_table_larger_than_two_by_two():
    # Given two groups counted in three categories
    group1 = [1, 2, 3]
    group2 = [4, 5, 0]

    # When Fisher's exact test is run with the default alternative
    statistic, pvalue = ea.run_fisher(group1, group2)

    # Then the statistic is the probability of the observed table, and the p-value,
    # which scipy estimates by random sampling, is close to the exact 21/143
    assert statistic == pytest.approx(0.020979, abs=1e-6)
    assert pvalue == pytest.approx(0.146853, abs=0.03)


def test_run_fisher_refuses_a_one_sided_test_of_a_larger_table():
    # Given a 2x3 table
    group1 = [1, 2, 3]
    group2 = [4, 5, 0]

    # When a one-sided test is asked for
    # Then the error says that only a 2x2 table can be tested one-sided
    with pytest.raises(ValueError, match=r"alternative='less'.*2x2"):
        ea.run_fisher(group1, group2, alternative="less")
