# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: all
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
#   kernelspec:
#     display_name: acore_py14
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Saccharin-treated _E. coli_: RNA-seq quality control, DESeq2 and enrichment
#
# An RNA-seq analysis of _Escherichia coli_ K-12 MG1655 treated with saccharin
# (`treatment`) or water (`control`), three biological replicates each, from
#
# > de Dios R, Gadar K, Proctor CR, et al. (2025). Saccharin disrupts bacterial cell
# > envelope stability and interferes with DNA replication dynamics. _EMBO Molecular
# > Medicine_ 17(5):993-1017.
# > [doi:10.1038/s44321-025-00219-1](https://doi.org/10.1038/s44321-025-00219-1)
#
# The authors grew the cultures in LB to early exponential phase (OD600 0.3) and added
# 1.4% saccharin or water for one hour (GEO
# [GSE276752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276752),
# BioProject [PRJNA1158806](https://www.ebi.ac.uk/ena/browser/view/PRJNA1158806)). They
# report that saccharin inhibits cell division and damages the cell envelope. Here the
# reads were processed with [nf-core/rnaseq](https://nf-co.re/rnaseq) (salmon). See the
# [dataset description](../example_data/PRJNA1158806.md) for the files.
#
# The analysis follows the R/Bioconductor scripts of the [DSP transcriptomics
# training](https://github.com/biosustain/dsp_transcriptomics_training) step by step,
# using acore functions instead of DESeq2, mulea and fgsea:
#
# 1. **Quality control**: library sizes, pre-filtering, size factors, distribution of
#    normalized counts, sample distances, PCA and the most variable genes.
# 2. **Differential expression** with DESeq2 (Wald test, apeGLM-shrunken log2 fold
#    changes), volcano and MA plots and a heatmap of the regulated genes.
# 3. **Functional enrichment** of KEGG pathways: over-representation analysis (ORA)
#    with Benjamini-Hochberg adjusted p-values and gene set enrichment analysis
#    (GSEA).
#
# The single functions are documented in the API guide under [differential regulation
# with DESeq2](../api/diff_reg/differential_regulation_two_groups_deseq2.ipynb) and
# [enrichment analysis](../api/enrichment_analysis.ipynb).

# %% tags=["hide-output"]
# %pip install acore vuecore

# %%
from pathlib import Path

import dsp_pandas
import numpy as np
import pandas as pd
import plotly.express as px
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from vuecore.interactive import get_embedding_plot

import acore.differential_regulation as ad
import acore.enrichment_analysis as ae
from acore.differential_regulation import deseq2
from acore.exploratory_analysis import decomposition, qc
from acore.multiple_testing import apply_pvalue_correction

dsp_pandas.format.set_pandas_options(max_columns=15, max_colwidth=50)

# %% [markdown]
# Parameters of this notebook

# %% tags=["parameters"]
# folder in the repository, searched from the working directory upwards
data_dir: str = "example_data/PRJNA1158806"
# fallback outside the repository (e.g. Google Colab): download from the main branch
github_url: str = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/refs/heads/main"
)
group: str = "group"
condition1: str = "treatment"
condition2: str = "control"  # reference level
min_count: int = 10  # pre-filtering: at least min_count reads ...
alpha: float = 0.05  # FDR threshold
lfc_cutoff: float = 1.0  # minimal absolute (shrunken) log2 fold change
n_top_pca: int = 500  # most variable genes used for the PCA (DESeq2's plotPCA)
n_top_heatmap: int = 50
permutations: int = 1000  # GSEA
seed: int = 42
colors: dict[str, str] = {"control": "#2c7bb6", "treatment": "#d7191c"}

# %% [markdown]
# ## Load data
# Inside a clone of the acore repository the data is read from the repository,
# otherwise it is downloaded from GitHub.

# %% tags=["hide-input"]
local_paths = [
    parent / data_dir
    for parent in (Path.cwd(), *Path.cwd().parents)
    if (parent / data_dir).is_dir()
]
base_path = local_paths[0] if local_paths else f"{github_url}/{data_dir}"
print(f"Loading data from: {base_path}")

# %% [markdown]
# Sample metadata: three control and three saccharin-treated (`sac`) samples.

# %% tags=["hide-input"]
metadata = pd.read_csv(f"{base_path}/metadata.tsv", sep="\t", index_col="sample")
metadata

# %% [markdown]
# Gene counts of salmon merged by nf-core/rnaseq, with one row per gene (locus tag)
# and one column per sample, and the gene symbols from the RefSeq annotation (GTF) to
# label the genes in plots.

# %% tags=["hide-input"]
counts_raw = pd.read_csv(
    f"{base_path}/salmon.merged.gene_counts.tsv", sep="\t", index_col="gene_id"
)
gene_names = pd.read_csv(
    f"{base_path}/gene_names.tsv", sep="\t", index_col="identifier"
)["gene_name"]
print(f"{counts_raw.shape[0]:,} genes x {counts_raw.shape[1] - 1} samples")
counts_raw.head()

# %% [markdown]
# ## Prepare the data
# acore functions expect samples as rows and genes as columns. Salmon reports estimated
# counts, which are rounded to integers for DESeq2 (the R script truncates them with
# `as.integer`, the pyDESeq2 script rounds). The order of the samples is checked
# against the metadata.

# %% tags=["hide-input"]
counts = counts_raw.drop(columns="gene_name").round().astype(int).T
counts.index.name = "sample"
assert counts.index.isin(metadata.index).all(), "samples missing in the metadata"
metadata = metadata.loc[counts.index]
groups = metadata[group]
counts.iloc[:, :8]

# %% [markdown]
# ## Quality control
# ### Are we working with raw counts?
# DESeq2 models raw counts. Normalized or transformed values (TPM, log2) would violate
# the negative binomial model. The library size is the total number of counts per
# sample.

# %% tags=["hide-input"]
library_sizes = counts.sum(axis=1).rename("total counts").to_frame().join(groups)
px.bar(
    library_sizes.reset_index(),
    x="sample",
    y="total counts",
    color=group,
    color_discrete_map=colors,
    title="Library sizes (total counts per sample)",
    template="plotly_white",
    width=790,
    height=450,
)

# %% [markdown]
# `C3` has about twice as many reads as the other samples. This is corrected by the
# size factors below.

# %% [markdown]
# ### Pre-filtering of low-count genes
# Keep genes with at least `min_count` reads in at least as many samples as the
# smallest group has. This removes genes without information before the testing and
# speeds up the analysis. (DESeq2's independent filtering removes further genes with
# low counts before the multiple testing correction.)

# %% tags=["hide-input"]
smallest_group_size = groups.value_counts().min()
keep = (counts >= min_count).sum(axis=0) >= smallest_group_size
counts_filtered = counts.loc[:, keep]
print(
    f"At least {min_count} counts in {smallest_group_size} or more samples:\n"
    f"Genes before filtering: {counts.shape[1]:,}\n"
    f"Genes after filtering : {counts_filtered.shape[1]:,}\n"
    f"Genes removed         : {(~keep).sum():,}"
)

# %% [markdown]
# ### Size factors
# DESeq2 normalizes for sequencing depth with the median-of-ratios method: a size factor
# per sample. Normalized counts are the counts divided by the size factor.

# %%
size_factors = deseq2.estimate_size_factors(counts_filtered)
size_factors.to_frame().join(library_sizes)

# %% [markdown]
# ### Distribution of normalized counts
# After normalization the distributions of the samples should be similar.

# %%
normalized = deseq2.normalize_counts(counts_filtered)
log_normalized = np.log2(normalized + 1)

# %% tags=["hide-input"]
px.box(
    log_normalized.stack()
    .rename("log2(normalized counts + 1)")
    .reset_index()
    .join(groups, on="sample"),
    y="sample",
    x="log2(normalized counts + 1)",
    color=group,
    color_discrete_map=colors,
    title="Normalized count distribution",
    template="plotly_white",
    width=790,
    height=450,
)

# %% [markdown]
# ### Variance stabilizing transformation
# The variance of counts increases with their mean, so highly expressed genes would
# dominate distances and the PCA. The variance stabilizing transformation (VST) removes
# this dependence ([Anders & Huber, 2010](https://doi.org/10.1186/gb-2010-11-10-r106)).
# The values are on a log2-like scale. Without a group (`blind=TRUE` in DESeq2) the
# transformation does not use the experimental design, which is what we want for
# quality control.

# %%
vst = deseq2.variance_stabilizing_transformation(counts_filtered)
vst.iloc[:, :8]

# %% [markdown]
# ### Sample-to-sample distances
# Euclidean distances between the samples on the VST values, clustered hierarchically.
# Replicates of the same condition should be closer to each other than to samples of
# the other condition.

# %% tags=["hide-input"]
distances = pd.DataFrame(
    squareform(pdist(vst, metric="euclidean")), index=vst.index, columns=vst.index
)
order = vst.index[leaves_list(linkage(pdist(vst), method="complete"))]
labels = [f"{s} | {groups[s]}" for s in order]
px.imshow(
    distances.loc[order, order].set_axis(labels).set_axis(labels, axis=1),
    color_continuous_scale="Blues_r",
    text_auto=".0f",
    title="Sample-to-sample distances (VST)",
    width=790,
    height=550,
)

# %% [markdown]
# Another view on the same question: the median Pearson correlation of each sample to
# the other samples of its group (`median_peer_r`) with acore's
# [`sample_qc`](acore.exploratory_analysis.qc.sample_qc).

# %%
qc.sample_qc(vst, group=groups)

# %% [markdown]
# ### Principal component analysis (PCA)
# As DESeq2's `plotPCA`, the PCA uses the `n_top_pca` genes with the highest variance
# of the VST values.

# %% tags=["hide-input"]
top_var_genes = vst.var().nlargest(n_top_pca).index
(scores, loadings, explained), pca_annotation = decomposition.run_pca(
    vst[top_var_genes].join(groups), group=group, components=5
)
explained_variance = pd.Series(
    explained, index=[f"PC{i}" for i in range(1, len(explained) + 1)]
)
explained_variance.rename("explained variance ratio").to_frame().T

# %%
fig = get_embedding_plot(
    (scores, None, explained),
    annotation=pca_annotation,
    title="PCA of the VST counts (top variable genes)",
    width=790,
    height=550,
)
fig

# %% [markdown]
# PC1 separates the conditions and explains most of the variance: saccharin has a
# large, consistent effect on transcription. `C3` is separated from the other controls
# on PC2. Remember that C3 was the sample with the largest library size, i.e. total
# counts.


# %% [markdown]
# ### Biplot: genes contributing most to the PCA
# Genes with long arrows along PC1 drive the separation of the conditions and are
# candidates for differentially expressed genes. The arrows show the 15 genes with the
# largest loadings on PC1.

# %%
top_pc1 = loadings["x"].abs().nlargest(15).index
fig = get_embedding_plot(
    (scores, loadings.loc[top_pc1], explained),
    annotation=pca_annotation,
    title="Biplot: genes with the largest loadings on PC1",
    width=790,
    height=650,
)
fig

# %% [markdown]
# The genes with the largest loadings on PC1 and PC2, with their gene names. PC1 is
# driven by genes such as the outer membrane porin _ompF_ (lower with saccharin) and the
# acid resistance genes _gadA_, _gadB_ and _gadC_ (higher). PC2 is driven by ribosomal
# RNA genes (_rrl_, _rrs_, _rrf_), which have much lower counts in `C3` than in the other
# controls. This points to a less efficient rRNA depletion in the library of `C3`
# rather than to a biological difference, and explains why `C3` is separated on PC2
# and has the largest library.

# %% tags=["hide-input"]
pd.concat(
    {
        pc: loadings[column]
        .abs()
        .nlargest(8)
        .index.to_series()
        .map(lambda g: f"{gene_names.get(g, g)} ({g})")
        .reset_index(drop=True)
        for pc, column in [("PC1", "x"), ("PC2", "y")]
    },
    axis=1,
)

# %% [markdown]
# ### Most variable genes
# Heatmap of the VST values of the `n_top_heatmap` most variable genes, scaled per gene
# (z-score) and clustered on genes and samples.


# %% tags=["hide-input"]
def clustered_heatmap(values: pd.DataFrame, title: str, labels: pd.Series):
    """Row-scaled heatmap (genes x samples) clustered on rows and columns."""
    z = values.sub(values.mean(axis=1), axis=0).div(values.std(axis=1), axis=0)
    rows = z.index[leaves_list(linkage(z, method="complete"))]
    cols = z.columns[leaves_list(linkage(z.T, method="complete"))]
    z = z.loc[rows, cols]
    z.index = [f"{labels.get(g, g)} ({g})" for g in z.index]
    z.columns = [f"{s} | {groups[s]}" for s in z.columns]
    return px.imshow(
        z,
        color_continuous_scale="RdBu_r",
        color_continuous_midpoint=0,
        aspect="auto",
        title=title,
        labels={"color": "z-score"},
        width=790,
        height=1000,
    )


clustered_heatmap(
    vst[vst.var().nlargest(n_top_heatmap).index].T,
    title=f"Top {n_top_heatmap} variable genes (VST, row-scaled)",
    labels=gene_names,
)

# %% [markdown]
# ## Differential expression with DESeq2
# [`run_deseq2`](acore.differential_regulation.run_deseq2) runs the DESeq2 Wald test
# for `condition1` vs. `condition2` (the reference): a positive `log2FC` means higher
# expression with saccharin. As in the training, the log2 fold changes are shrunken
# with apeGLM (`shrink_lfc=True`) to rank and filter genes; the p-values are those of
# the Wald test.

# %%
results = (
    ad.run_deseq2(
        counts_filtered.join(groups),
        condition1=condition1,
        condition2=condition2,
        group=group,
        alpha=alpha,
        shrink_lfc=True,
    )
    .assign(gene_name=lambda d: d["identifier"].map(gene_names))
    .sort_values("padj", na_position="last")
)
results.head(10)

# %% [markdown]
# Summary in the style of DESeq2's `summary(res)`: genes with a missing adjusted
# p-value are outliers (Cook's distance) or removed by independent filtering.

# %% tags=["hide-input"]
pd.Series(
    {
        "genes tested (after pre-filtering)": len(results),
        "Cook's outliers (pvalue NaN)": results["pvalue"].isna().sum(),
        "low counts (padj NaN)": (
            results["padj"].isna() & results["pvalue"].notna()
        ).sum(),
        f"padj < {alpha}, log2FC > 0": (
            results["rejected"] & (results["log2FC"] > 0)
        ).sum(),
        f"padj < {alpha}, log2FC < 0": (
            results["rejected"] & (results["log2FC"] < 0)
        ).sum(),
    },
    name="number of genes",
).to_frame()

# %% [markdown]
# ### Significant genes
# Significant genes have an adjusted p-value below `alpha` and an absolute (shrunken)
# log2 fold change of at least `lfc_cutoff`, i.e. at least a doubling or halving.

# %% tags=["hide-input"]
tested = results.dropna(subset=["padj"])
significant = tested.query("padj < @alpha and abs(log2FC) >= @lfc_cutoff")
print(
    f"Total genes tested      : {len(tested):,}\n"
    f"Significant genes       : {len(significant):,}\n"
    f"Upregulated (LFC >= {lfc_cutoff:g})  : {(significant['log2FC'] > 0).sum():,}\n"
    f"Downregulated (LFC <= -{lfc_cutoff:g}): {(significant['log2FC'] < 0).sum():,}"
)
significant[
    ["identifier", "gene_name", "baseMean", "log2FC", "lfcSE", "pvalue", "padj"]
]

# %% [markdown]
# ### Volcano plot
# Adjusted p-values against the shrunken log2 fold changes; the dashed lines are the
# cutoffs. The ten genes with the smallest adjusted p-value are labeled.

# %% tags=["hide-input"]
volcano = tested.assign(
    significance=lambda d: np.select(
        [
            (d["padj"] < alpha) & (d["log2FC"] >= lfc_cutoff),
            (d["padj"] < alpha) & (d["log2FC"] <= -lfc_cutoff),
        ],
        ["Up", "Down"],
        default="NS",
    ),
    **{"-log10 padj": lambda d: -np.log10(d["padj"].clip(lower=1e-300))},
)
top_labels = volcano.query("significance != 'NS'").nsmallest(10, "padj")
fig = px.scatter(
    volcano,
    x="log2FC",
    y="-log10 padj",
    color="significance",
    color_discrete_map={"Up": "#d7191c", "Down": "#2c7bb6", "NS": "lightgrey"},
    hover_data=["identifier", "gene_name", "baseMean", "padj"],
    title=f"Volcano plot: {condition1} vs. {condition2}",
    labels={"log2FC": "log2 fold change (shrunken)", "-log10 padj": "-log10 padj"},
    template="plotly_white",
    width=790,
    height=600,
)
for x in (-lfc_cutoff, lfc_cutoff):
    fig.add_vline(x=x, line_dash="dash", line_width=1)
fig.add_hline(y=-np.log10(alpha), line_dash="dash", line_width=1)
for _, row in top_labels.iterrows():
    fig.add_annotation(
        x=row["log2FC"],
        y=row["-log10 padj"],
        text=row["gene_name"],
        showarrow=False,
        yshift=10,
    )
fig

# %% [markdown]
# ### MA plot
# Log2 fold changes against the mean of the normalized counts, without (left) and with
# (right) apeGLM shrinkage. Without shrinkage, genes with low counts show large but
# noisy fold changes, so the cloud widens on the left. Shrinkage pulls these fold
# changes towards zero, while the well-measured genes with high counts keep theirs.
# The unshrunken fold changes come from the same test without `shrink_lfc`; the
# p-values are the same in both.

# %%
log2fc_unshrunken = ad.run_deseq2(
    counts_filtered.join(groups),
    condition1=condition1,
    condition2=condition2,
    group=group,
    alpha=alpha,
).set_index("identifier")["log2FC"]
log2fc_unshrunken.head(5)

# %% tags=["hide-input"]
ma = pd.concat(
    {
        "unshrunken (MLE)": tested.assign(
            log2FC=lambda d: d["identifier"].map(log2fc_unshrunken)
        ),
        "shrunken (apeGLM)": tested,
    },
    names=["log2FC estimate"],
).reset_index(level=0)
ma[f"padj < {alpha}"] = ma["padj"] < alpha
fig = px.scatter(
    ma,
    x="baseMean",
    y="log2FC",
    color=f"padj < {alpha}",
    facet_col="log2FC estimate",
    color_discrete_map={True: "#d7191c", False: "lightgrey"},
    log_x=True,
    hover_data=["identifier", "gene_name", "padj"],
    title=f"MA plot: {condition1} vs. {condition2}",
    labels={"baseMean": "mean of normalized counts", "log2FC": "log2 fold change"},
    template="plotly_white",
    width=790,
    height=550,
)
for y in (-lfc_cutoff, lfc_cutoff):
    fig.add_hline(y=y, line_dash="dash", line_width=1)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
fig

# %% [markdown]
# ### Counts of the top gene
# Normalized counts per sample of the gene with the smallest adjusted p-value (DESeq2's
# `plotCounts`).

# %% tags=["hide-input"]
top_gene = significant["identifier"].iloc[0]
px.strip(
    normalized[[top_gene]].join(groups).reset_index(),
    x=group,
    y=top_gene,
    color=group,
    color_discrete_map=colors,
    hover_data=["sample"],
    log_y=True,
    title=f"Normalized counts of {gene_names[top_gene]} ({top_gene})",
    labels={top_gene: "normalized count"},
    template="plotly_white",
    width=790,
    height=450,
).update_traces(marker_size=12)

# %% [markdown]
# ### Heatmap of the significant genes
# The `n_top_heatmap` significant genes with the smallest adjusted p-value. As in the
# training, the VST uses the design here (`blind=FALSE` in DESeq2), as the groups are
# already known.

# %%
vst_design = deseq2.variance_stabilizing_transformation(counts_filtered, group=groups)
top_significant = significant.nsmallest(n_top_heatmap, "padj")["identifier"]
clustered_heatmap(
    vst_design[top_significant].T,
    title=f"Top {n_top_heatmap} DE genes: {condition1} vs. {condition2} "
    "(VST, row-scaled)",
    labels=gene_names,
)

# %% [markdown]
# ## Functional enrichment of KEGG pathways
# Which pathways do the regulated genes belong to? The KEGG pathways of _E. coli_ K-12
# MG1655 are given in a long table with one row per gene (locus tag) and pathway.

# %% tags=["hide-input"]
kegg = pd.read_csv(f"{base_path}/kegg_pathways.tsv", sep="\t")
print(
    f"{kegg['annotation'].nunique()} pathways, "
    f"{kegg['identifier'].nunique():,} genes in at least one pathway, "
    f"{tested['identifier'].isin(kegg['identifier']).sum():,} of the "
    f"{len(tested):,} tested genes"
)
kegg.head()

# %% [markdown]
# ### Over-representation analysis (ORA)
# Fisher's exact test of whether the up- (and separately the down-) regulated genes are
# over-represented in a pathway, compared to all tested genes. The p-values are adjusted
# with the Benjamini-Hochberg (BH) procedure, the standard FDR control and the same as
# for the GSEA below, so that both methods can be compared. (The workshop uses mulea's
# empirical FDR from permutations of random gene sets, which accounts for the overlap of
# pathways and is less stringent; it is available with `correction="efdr"`.) See the
# [enrichment API example](../api/enrichment_analysis.ipynb) for details.

# %%
ora = ae.run_up_down_regulation_enrichment(
    regulation_data=tested,
    annotation=kegg,
    pval_col="padj",
    correction_alpha=alpha,
    lfc_cutoff=lfc_cutoff,
    correction="fdr_bh",
)
ora_significant = ora.query("rejected").sort_values(["direction", "padj"])
print(
    f"Pathways tested: {ora['terms'].nunique()}; significant: "
    + ", ".join(
        f"{n} {direction}"
        for direction, n in ora_significant["direction"].value_counts().items()
    )
)
ora_significant[
    ["direction", "terms", "foreground", "background", "pvalue", "padj", "odds_ratio"]
]

# %% [markdown]
# The workshop training notes that some hits are spurious: KEGG maps of degradation
# pathways of plant or industrial compounds (e.g. pinene, camphor, caprolactam) contain
# _E. coli_ genes of general enzyme classes. These are removed before plotting.

# %% tags=["hide-input"]
spurious = "pinene|camphor|caprolactam"
ora_clean = ora_significant[
    ~ora_significant["terms"].str.contains(spurious, case=False)
].assign(**{"-log10 padj": lambda d: -np.log10(d["padj"].clip(lower=1e-10))})
fig = px.bar(
    ora_clean.sort_values("-log10 padj"),
    x="-log10 padj",
    y="terms",
    color="direction",
    facet_row="direction",
    text="foreground",
    orientation="h",
    color_discrete_sequence=["#C1666B", "#406E8E"],
    title=f"ORA: enriched KEGG pathways (BH padj < {alpha}); "
    "labels: number of regulated genes",
    labels={"terms": ""},
    template="plotly_white",
    width=790,
    height=250 + 25 * len(ora_clean),
)
fig.update_yaxes(matches=None)
fig.add_vline(x=-np.log10(alpha), line_dash="dash", line_width=1)
fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
fig

# %% [markdown]
# ### Gene set enrichment analysis (GSEA)
# GSEA uses all tested genes, ranked by a score, and tests whether the genes of a
# pathway are found at the top (activated) or bottom (suppressed) of the ranking. No
# cutoff on the fold change or p-value is needed. As in the training, the ranking score
# is the sign of the log2 fold change times the `-log10 pvalue` (the training removes
# genes with a p-value of 0; acore caps their `-log10 pvalue` at about 307.65
# instead), and gene sets with 10 to 500 tested genes are used.
# [`run_gsea`](acore.enrichment_analysis.run_gsea) runs the prerank GSEA of gseapy
# with `permutations` gene permutations.

# %%
ranked = tested.assign(
    rank_metric=lambda d: np.sign(d["log2FC"]) * d["-log10 pvalue"]
).sort_values("rank_metric", ascending=False)
gsea = ae.run_gsea(
    regulation_data=ranked,
    annotation=kegg,
    ranking_col="rank_metric",
    min_size=10,
    max_size=500,
    permutation_num=permutations,
    seed=seed,
    correction_alpha=alpha,
)
# fgsea reports Benjamini-Hochberg adjusted nominal p-values (padj)
gsea["padj (BH)"] = apply_pvalue_correction(
    gsea["NOM p-val"].astype(float).to_numpy(), alpha=alpha, method="fdr_bh"
)[1]
gsea = gsea.sort_values("NOM p-val")
print(
    f"Pathways tested: {len(gsea)}; nominal p < {alpha}: "
    f"{(gsea['NOM p-val'] < alpha).sum()}; "
    f"FDR q-val < {alpha}: {(gsea['FDR q-val'] < alpha).sum()}; "
    f"padj (BH) < {alpha}: {(gsea['padj (BH)'] < alpha).sum()}"
)
gsea[["Term", "ES", "NES", "NOM p-val", "FDR q-val", "padj (BH)", "Tag %"]].head(15)

# %% [markdown]
# No pathway passes an FDR of `alpha`, neither with gseapy's FDR (`FDR q-val`) nor with
# the Benjamini-Hochberg adjusted nominal p-values that fgsea reports. The result is
# borderline also in the training: there fgsea finds two pathways with an adjusted
# p-value just below 0.05 (ABC transporters and phenylalanine metabolism, both 0.048),
# which are also on top here with almost the same NES. fgsea estimates small p-values
# more precisely (adaptive multilevel sampling) than a fixed number of permutations.
#
# As in the training, the normalized enrichment scores (NES) are shown for the pathways
# with a nominal p-value below `alpha`: positive for pathways activated by saccharin,
# negative for suppressed ones.

# %%
gsea_nominal = gsea[gsea["NOM p-val"] < alpha].sort_values("NES")
px.bar(
    gsea_nominal.assign(
        direction=lambda d: np.where(d["NES"] > 0, "Activated", "Suppressed")
    ),
    x="NES",
    y="Term",
    color="direction",
    color_discrete_map={"Activated": "#C1666B", "Suppressed": "#406E8E"},
    orientation="h",
    hover_data=["NOM p-val", "FDR q-val", "padj (BH)"],
    title=f"GSEA: KEGG pathways with a nominal p-value < {alpha}",
    labels={"Term": ""},
    template="plotly_white",
    width=790,
    height=250 + 25 * len(gsea_nominal),
)

# %% [markdown]
# ### Comparing ORA and GSEA
# ORA tests only the genes passing the cutoffs, GSEA uses the full ranking. Pathways
# found by both are the most robust; pathways only found by GSEA are often shifted
# consistently by many genes with small fold changes. Both methods report
# Benjamini-Hochberg adjusted p-values (ORA `padj`, GSEA `padj (BH)`), but as no GSEA
# pathway passes `alpha` after the adjustment, the GSEA pathways with a nominal p-value
# below `alpha` are used here; their `GSEA_padj (BH)` is shown alongside.

# %% tags=["hide-input"]
ora_terms = set(ora_clean["terms"])
gsea_terms = set(gsea_nominal["Term"])
comparison = pd.DataFrame(
    {
        "pathway": sorted(ora_terms | gsea_terms),
    }
).assign(
    ORA=lambda d: d["pathway"].isin(ora_terms),
    GSEA=lambda d: d["pathway"].isin(gsea_terms),
    ORA_direction=lambda d: d["pathway"].map(
        ora_clean.groupby("terms")["direction"].agg(", ".join)
    ),
    GSEA_NES=lambda d: d["pathway"].map(gsea_nominal.set_index("Term")["NES"]),
    **{
        "GSEA_padj (BH)": lambda d: d["pathway"].map(
            gsea_nominal.set_index("Term")["padj (BH)"]
        )
    },
)
print(
    f"both: {(comparison['ORA'] & comparison['GSEA']).sum()}, "
    f"ORA only: {(comparison['ORA'] & ~comparison['GSEA']).sum()}, "
    f"GSEA only: {(~comparison['ORA'] & comparison['GSEA']).sum()}"
)
comparison.sort_values(["ORA", "GSEA"], ascending=False)

# %% [markdown]
# ## Comparison with the publication
# de Dios et al. (2025) mapped the reads with HISAT2 and used DESeq. They report 724
# differentially regulated genes with an absolute log fold change above 1 (419 down,
# 305 up with saccharin), with the outer membrane porin _ompF_ as the most
# downregulated gene, and an upregulation of O-antigen LPS and peptidoglycan
# biosynthesis and of the KEGG pathway "beta-Lactam resistance".

# %% tags=["hide-input"]
most_down = significant.nsmallest(1, "log2FC").iloc[0]
pd.DataFrame(
    {
        "publication": [724, 419, 305, "ompF"],
        "this analysis": [
            len(significant),
            (significant["log2FC"] < 0).sum(),
            (significant["log2FC"] > 0).sum(),
            most_down["gene_name"],
        ],
    },
    index=[
        "regulated genes",
        "down with saccharin",
        "up with saccharin",
        "most downregulated gene",
    ],
)

# %% [markdown]
# The numbers of regulated genes are similar, and _ompF_ is the most downregulated gene
# in both analyses. The pathways named by the authors in this analysis:

# %% tags=["hide-input"]
envelope = "Lipopolysaccharide|O-Antigen|Peptidoglycan|beta-Lactam|Exopolysaccharide"
pd.concat(
    {
        "ORA": ora.loc[
            ora["terms"].str.contains(envelope, case=False),
            ["terms", "direction", "foreground", "padj"],
        ].set_index("terms"),
        "GSEA": gsea.loc[
            gsea["Term"].str.contains(envelope, case=False),
            ["Term", "NES", "NOM p-val", "padj (BH)"],
        ].set_index("Term"),
    },
    axis=1,
)

# %% [markdown]
# Lipopolysaccharide and peptidoglycan biosynthesis are not enriched here,
# and the KEGG pathway "beta-Lactam resistance" (`eco01501`) is not part of the KEGG
# pathways cached by the DSP workshop training on transcriptomics, so it cannot be tested
# with this annotation (you could pull the information again from UNIPROT or KEGG).
# Exopolysaccharide biosynthesis, in _E. coli_ K-12 the synthesis of colanic acid, is
# enriched among the upregulated genes (ORA) and the most activated pathway in the GSEA;
# colanic acid is produced in response to cell envelope stress, which fits the envelope
# damage reported by the authors. Different read mapping (HISAT2 vs. salmon), cutoffs and
# pathway enrichment methods (limma's `kegga` in the publication) contribute to the
# differences.

# %% [markdown]
# ## Summary
#
# | Step | Training (R) | acore |
# |---|---|---|
# | Size factors, normalized counts | `estimateSizeFactors`, `counts(normalized=TRUE)` | `deseq2.estimate_size_factors`, `deseq2.normalize_counts` |
# | Variance stabilization | `varianceStabilizingTransformation` | `deseq2.variance_stabilizing_transformation` |
# | Sample QC, PCA | `dist`, `plotPCA`, `prcomp` | `qc.sample_qc`, `decomposition.run_pca` |
# | Differential expression | `DESeq`, `results`, `lfcShrink(type="apeglm")` | `run_deseq2(..., shrink_lfc=True)` |
# | ORA | mulea (eFDR) | `run_up_down_regulation_enrichment` (BH; eFDR with `correction="efdr"`) |
# | GSEA | fgsea | `run_gsea` (gseapy prerank) |
#
# Saccharin changes the expression of a large part of the _E. coli_ genome: the
# conditions separate on PC1 (85% of the variance), 644 genes are regulated at least
# two-fold with an adjusted p-value below `alpha` (training: 646 with R's DESeq2), and
# pathways of carbon source uptake and degradation (PTS, ABC transporters, pentose and
# glucuronate interconversions) and oxidative phosphorylation are lower with saccharin.
# The small differences to the training come from rounding instead of truncating the
# estimated counts and from pyDESeq2 vs. DESeq2 (e.g. dispersion fitting).
