# PRJNA1158806 - saccharin-treated _E. coli_ K-12 MG1655 (RNA-seq)

Bulk RNA-seq of _Escherichia coli_ str. K-12 substr. MG1655 treated with saccharin
(`treatment`, samples `sac1`-`sac3`) or a mock treatment with water (`control`, samples
`C1`-`C3`), three biological replicates each.

- publication: de Dios R, Gadar K, Proctor CR, et al. (2025). Saccharin disrupts
  bacterial cell envelope stability and interferes with DNA replication dynamics.
  _EMBO Molecular Medicine_ 17(5):993-1017.
  [doi:10.1038/s44321-025-00219-1](https://doi.org/10.1038/s44321-025-00219-1),
  PMID [40169895](https://pubmed.ncbi.nlm.nih.gov/40169895/),
  [PMC12081710](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081710/)
- data: GEO [GSE276752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276752),
  ENA/SRA BioProject [PRJNA1158806](https://www.ebi.ac.uk/ena/browser/view/PRJNA1158806)
- experiment (from the publication): overnight cultures diluted 1:100 in LB, grown at
  37 °C and 180 rpm to early exponential phase (OD600 0.3), then 1.4% saccharin or the
  same volume of water was added and the cultures were grown for one more hour.
- results of the authors: 724 differentially regulated genes (419 down, 305 up,
  |log fold change| > 1; reads mapped with HISAT2, DESeq). The most downregulated gene is
  the outer membrane porin _ompF_; O-antigen LPS and peptidoglycan biosynthesis and
  KEGG "beta-Lactam resistance" are upregulated, which the authors read as a response
  to cell envelope damage similar to that caused by beta-lactam antibiotics.
- processing of the tables here (copied from the [DSP transcriptomics
  training](https://github.com/biosustain/dsp_transcriptomics_training)): the reads
  were processed with [nf-core/rnaseq](https://nf-co.re/rnaseq) (v3.23, salmon) against
  the RefSeq genome
  [GCF_000005845.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/), so
  the counts differ from those of the publication.

| File | Content |
|---|---|
| `salmon.merged.gene_counts.tsv` | estimated gene counts (genes x samples) with `gene_id` (locus tag, e.g. `b0001`) and `gene_name`; not integers, round before DESeq2 |
| `metadata.tsv` | `sample`, `group` (`control`, `treatment`), `replicate` |
| `gene_names.tsv` | `identifier` (locus tag), `gene_name` (symbol, locus tag if none) and `gene_biotype`, extracted from the RefSeq GTF |
| `kegg_pathways.tsv` | KEGG pathways of _E. coli_ K-12 MG1655 (`eco`) in long format: `identifier` (locus tag), `gene_symbol`, `annotation_id` (e.g. `eco00010`), `annotation` (pathway name); exported from the cached KEGG tables (KEGGREST) of the training |

Loading snippet:

```python
import pandas as pd

base = "example_data/PRJNA1158806"  # or the raw GitHub URL of the folder
counts = pd.read_csv(
    f"{base}/salmon.merged.gene_counts.tsv", sep="\t", index_col="gene_id"
)
metadata = pd.read_csv(f"{base}/metadata.tsv", sep="\t", index_col="sample")

# acore layout: samples as rows, integer counts as columns, plus a group column
df = counts.drop(columns="gene_name").round().astype(int).T.join(metadata["group"])
```
