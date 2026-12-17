# Overview

Complete analyses of a dataset, chaining several acore modules and interpreting the
results. The individual functions are documented in the [API guide](../api/overview.md). How
the datasets were obtained and prepared is described under [example
data](../example_data/overview.md).

## Metabolomics and lipidomics

### Metabolomics quality control

The [quality control analysis](quality_control.ipynb) uses missingness, correlation, PCA,
pooled QC injections, and blanks to identify samples and features for review.

### Phage-resistant _E. coli_ metabolomics

[UMAP and differential analysis](MTBLS13411_metabolomics.ipynb) of the metabolome of
phage-resistant enterotoxigenic _Escherichia coli_ (MetaboLights
[MTBLS13411](https://www.ebi.ac.uk/metabolights/editor/MTBLS13411/files)).

- data: [example_data/MTBLS13411](../../example_data/MTBLS13411), with features and metadata
  combined in
  [MTBLS13411_omics_and_meta.csv](../../example_data/MTBLS13411/MTBLS13411_omics_and_meta.csv)
- description and loading snippet: [MTBLS13411](../example_data/MTBLS13411.md)

### Arabidopsis seedling lipidomics

[Quality control, filtering, drift correction, differential analysis and lipid class
enrichment](arabidopsis_seedling_lipidomics.ipynb) of 337 lipid species in three groups
of _Arabidopsis thaliana_ seedlings with pooled QC samples, from [Kehelpannala et al.
(2021)](https://doi.org/10.1111/tpj.15278).

- data:
  [example_data/aradopsis_seedling_lipids](../../example_data/aradopsis_seedling_lipids),
  with an artificial injection order for the drift correction

## Proteomics

### Ovarian Cancer Enrichment Analysis

[Enrichment analysis](ovarian_cancer_enrichment.ipynb) of the ovarian cancer proteome
from [Coscia et al. (2018)](https://doi.org/10.1016/j.cell.2018.08.065) (PRIDE
[PXD010372](https://www.ebi.ac.uk/pride/archive/projects/PXD010372)).

- data: [example_data/PXD010372](../../example_data/PXD010372) (processed tables in
  [`processed`
  folder](https://github.com/Multiomics-Analytics-Group/acore/tree/main/example_data/PXD010372/processed))
- preparation: [ovarian cancer download notebook](../example_data/ovarian_cancer.ipynb)

### PXD040621 proteomics reanalysis

[Data analysis](/downloaded/PXD040621_analysis) of PRIDE
[PXD040621](https://www.ebi.ac.uk/pride/archive/projects/PXD040621), taken from the [DSP
proteomics course](https://github.com/biosustain/dsp_course_proteomics_intro).

## Transcriptomics

### Saccharin-treated _E. coli_ RNA-seq

[Quality control, DESeq2 and KEGG enrichment](PRJNA1158806_transcriptomics.ipynb) of
_Escherichia coli_ K-12 MG1655 treated with saccharin vs. control from [de Dios et al.
(2025)](https://doi.org/10.1038/s44321-025-00219-1) (GEO
[GSE276752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276752)), following
the R scripts of the [DSP transcriptomics
training](https://github.com/biosustain/dsp_transcriptomics_training) with acore.

- data: [example_data/PRJNA1158806](../../example_data/PRJNA1158806), gene counts from
  nf-core/rnaseq and KEGG pathways
- description and loading snippet: [PRJNA1158806](../example_data/PRJNA1158806.md)
