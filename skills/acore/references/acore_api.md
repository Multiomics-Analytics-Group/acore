# acore API map

Compact module → function reference for the `acore` package (Analytics Core). Import each
capability from its submodule; `import acore` alone exposes nothing but `__version__`. Most
`run_*` functions return `pandera`-validated DataFrames (schemas in `acore.types`).

## Preprocessing

**`acore.normalization`**

- `normalize_data(data, method="median", normalize=None, drop_cols=None)` — method ∈ {`median`, `median_polish`,
  `median_zero`, `quantile`, `linear`, `zscore`}. `normalize` is an axis (`"samples"` rows or
  `"features"` columns), not a column subset; it normalizes every numeric column, so pass only the
  feature columns.
- `normalize_data_per_group(data, group, method="median", normalize=None, drop_cols=None)`
- strategies (`acore.normalization.strategies`): `median_normalization`, `median_zero_normalization`,
  `zscore_normalization`, `median_polish_normalization`, `quantile_normalization`, `linear_normalization`.

**`acore.imputation_analysis`**

All imputation functions share one contract: `drop_cols` columns are removed from the
result (the `group` column is kept and returned first), numeric columns are imputed, and
other non-numeric columns are returned unchanged, in their original order, with a
`UserWarning`.

- `imputation_KNN(data, drop_cols=None, group=None, cutoff=0.6, alone=True, n_neighbors=3)`
- `imputation_mixed_norm_KNN(...)`
- `imputation_normal_distribution(data, drop_cols=None, shift=1.8, nstd=0.3, random_state=112736)`

**`acore.batch_correction`**

- `combat_batch_correction(data, batch_col, *, drop_cols=None, keep_batch_col=False)` — ComBat via inmoose; `keep_batch_col=True` keeps the batch labels in the result (e.g. to colour a later PCA).

## Differential regulation / expression — `acore.differential_regulation`

`run_anova` runs `run_ttest` for exactly two groups (paired or unpaired samples). For
more than two groups, it runs `run_repeated_measurements_anova` if a `subject` column is
provided and the samples are paired (every subject is measured in more than one group), otherwise
it runs a one-way anova across all groups with pairwise t-tests as posthoc tests for each
pair of groups. `non_par` is only supported for exactly two groups (ignored with a
warning otherwise).

Use `run_ancova` when you want to control for a covariate. It is a one-way ANCOVA (one
grouping variable plus covariates); paired data raises a `ValueError` (`subject` is only
used for that check) and `non_par` is ignored with a warning. Permutation-based FDR is only
available in `run_anova`/`run_ttest` for unpaired data.

Use `run_mixed_anova` when the same subjects are measured under several conditions of one
factor, for example timepoints, and also differ on a between-subject factor such as
treatment. Use `run_two_way_anova` when every sample is an independent observation and
you want main effects and the interaction.

- `run_anova(df, group, alpha=0.05, drop_cols=None, subject=None, permutations=0,
correction="fdr_bh", is_logged=True, non_par=False)`
- `run_ttest(df, group, condition1=None, condition2=None, alpha=0.05, drop_cols=None,
subject=None, correction="fdr_bh", permutations=0, is_logged=True, non_par=False)`
- `run_deseq2(df, group, condition1=None, condition2=None, alpha=0.05, drop_cols=None, shrink_lfc=False, reference=None, cooks_filter=True, refit_cooks=True, min_replicates=7, independent_filter=True)`
  — DESeq2 Wald test (numpy/scipy port of pyDESeq2, `~group` design) on raw integer
  counts, not normalized or logged data: round salmon estimated counts first. All groups
  in `df` are used for the dispersion fit. Returns `baseMean`, `log2FC`, `lfcSE`, `stat`,
  `pvalue`, `padj` plus the shared t-test columns; `shrink_lfc=True` gives apeGLM-shrunken
  `log2FC`/`lfcSE` with unchanged p-values.
- DESeq2 helpers for QC of raw counts (`acore.differential_regulation.deseq2`, samples x
  genes counts): `estimate_size_factors(counts)` (median of ratios),
  `normalize_counts(counts)`, `variance_stabilizing_transformation(counts, group=None)`
  (VST, `blind=TRUE` without `group`) for distances, PCA and heatmaps. Full example:
  `docs/analyses/PRJNA1158806_transcriptomics.py`.
- `run_ancova(...)`, `run_repeated_measurements_anova(...)`, `run_mixed_anova(...)`,
  `run_two_way_anova(...)`, `run_diff_analysis(...)` (deprecated, use `run_ttest`)
- `subject`/`group` (and `within`/`between`) take a column name or a Series indexed like
  `df`. `subject=None` (the default of `run_anova`, `run_ttest`, `run_ancova` and
  `run_two_way_anova`) means unpaired samples; `run_repeated_measurements_anova(df,
subject, within, ...)` and `run_mixed_anova(df, subject, within, between, ...)` require
  it.
- underlying tests (`acore.differential_regulation.tests`): `calculate_ttest`, `calculate_anova`,
  `calculate_ancova`, `calculate_thsd`, `calculate_pairwise_ttest`,
  `calculate_repeated_measures_anova`, `eta_squared`.

## Multiple testing — `acore.multiple_testing`

- `apply_pvalue_correction(pvalues, alpha=0.05, method="bonferroni")` → `(rejected, adjusted)`.
- `apply_pvalue_fdrcorrection(pvalues, alpha=0.05, method="indep")`
- `apply_pvalue_twostage_fdrcorrection(pvalues, alpha=0.05, method="bh")`
- `apply_pvalue_permutation_fdrcorrection(...)`, `correct_pairwise_ttest(...)`

## Enrichment — `acore.enrichment_analysis`

- `run_enrichment(data, foreground_id, background_id, foreground_pop, background_pop, min_detected_in_set=2, annotation_col="annotation", group_col="group", identifier_col="identifier", method="fisher", correction="fdr_bh", correction_alpha=0.05)`
- `run_regulation_enrichment(...)`, `run_up_down_regulation_enrichment(...)`,
  `run_site_regulation_enrichment(...)`, `run_ssgsea(...)`
- annotations helper: `acore.enrichment_analysis.annotate`.

## Exploratory / decomposition

**`acore.exploratory_analysis`** — functions live in submodules, not the package namespace.

- `decomposition`: `run_pca(data, drop_cols=None, group=None, annotation_cols=None, components=2, dropna=True)`, `run_tsne(...)`, `run_umap(...)`
- `variation`: `calculate_coefficient_variation(df) -> pd.Series`
- `qc`: `sample_qc(data, group, method="pearson", min_shared=0.8) -> pd.DataFrame` — per-sample `group`, `missing_pct`, `median_peer_r` (median within-group correlation; pairs need `min_shared` of features in common), `peers_compared`. `group` is a column label or a Series indexed like `data`; pass log-transformed intensities. `feature_qc(data, group, qc="QC", blank="Blank", missing_max=0.2, blank_threshold=0.5) -> pd.DataFrame` — per-feature `missing_pct_<group>` for each study group (groups other than `qc`/`blank`), `worst_group_missing_pct`, `coverage_flag` (any study group above `missing_max`), `qc_missing_pct`, `qc_cv_pct` (only for features observed in all QC samples), `blanks_observed`, `blank_to_study`, `blank_flag` (as `filter_metabolomics.filter_blanks`). Same `group` handling; pass linear intensities. Flags only mark features, none are dropped.
- `missing`: `extract_number_missing(data, min_valid, drop_cols=None, group=None)`, `extract_percentage_missing(data, missing_max, drop_cols=None, group=None, how="all")`

**`acore.decomposition`** — `pca.py`, `umap.py` (lower-level building blocks).

## Correlation — `acore.correlation_analysis`

- `run_correlation(df, alpha=0.05, subject=None, group=None, method="pearson",
correction="fdr_bh", numeric_only=True, dropna=True, drop_cols=None)`
- `run_multi_correlation(df_dict, on, alpha=0.05, subject=None, group=None,
- method="pearson", correction="fdr_bh", drop_cols=None)`, `run_rm_correlation(df,
- subject, alpha=0.05, correction="fdr_bh", drop_cols=None)`,
`run_efficient_correlation(data, method="pearson", drop_cols=None)`, `calculate_correlations(x, y, method="pearson")`

## Other domains

- **`acore.kaplan_meier_analysis`** (survival, lifelines): `run_km`, `get_km_results`,
  `get_hazard_ratio_results`.
- **`acore.network_analysis`**: `get_network_communities`, `get_louvain_partitions`,
  `get_snf_affinities`, `get_snf_clusters`, `run_snf`. `run_snf` returns an `SNFResult`
  named tuple `(feature_scores, fused_network, clusters, silhouette)`; the fused network
  is a samples x samples DataFrame. SNF building blocks ported from snfpy (`make_affinity`,
  `snf`, `get_n_clusters`, `silhouette_score`, `rank_feature_by_nmi`) are in
  `acore.network_analysis.snfpy`.
- **`acore.wgcna_analysis`** (PyWGCNA): weighted gene co-expression networks.
- **`acore.tda_analysis`** (kmapper): `run_mapper(...)`.
- **`acore.power_analysis`**: `power_analysis(...)`.
- **`acore.publications_analysis`**: `get_publications_abstracts(...)` (PubMed/Medline).
- **`acore.sklearn`**: `transform_DataFrame(X, fct)` — DataFrame-preserving sklearn helpers.
- **`acore.io`**: `uniprot` (`fetch_annotations`, `process_annotations`), `pride`
  (`download_PRIDE_data`), `ftp`, `http`, `uncompress`.

## Validated output schemas — `acore.types`

`differential_analysis` (e.g. `AnovaSchema`, `AnovaSchemaMultiGroup`), `enrichment_analysis`,
`exploratory_analysis`, `network_analysis` (`SNFFeatureScoresSchema`, `SNFClustersSchema`,
`SNFFusedNetworkSchema`, `SNFResult`). Use these to know the exact result columns (`padj`, `log2FC`, `rejected`,
`terms`, etc.).
