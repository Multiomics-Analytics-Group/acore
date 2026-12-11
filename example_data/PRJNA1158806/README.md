# PRJNA1158806 - saccharin-treated _E. coli_ K-12 MG1655 (RNA-seq)

Bulk RNA-seq of _Escherichia coli_ str. K-12 substr. MG1655 grown with saccharin
(`treatment`, samples `sac1`-`sac3`) or without (`control`, samples `C1`-`C3`), three
biological replicates each, paired-end Illumina NextSeq 2000.

- study: "Alteration of global transcription by saccharin in Escherichia coli K12",
  GEO [GSE276752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276752),
  ENA/SRA BioProject [PRJNA1158806](https://www.ebi.ac.uk/ena/browser/view/PRJNA1158806)
- processing and tables copied from the [DSP transcriptomics
  training](https://github.com/biosustain/dsp_transcriptomics_training): the reads were
  processed with [nf-core/rnaseq](https://nf-co.re/rnaseq) (v3.23, salmon) against the
  RefSeq genome [GCF_000005845.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/)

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
counts = pd.read_csv(f"{base}/salmon.merged.gene_counts.tsv", sep="\t", index_col="gene_id")
metadata = pd.read_csv(f"{base}/metadata.tsv", sep="\t", index_col="sample")

# acore layout: samples as rows, integer counts as columns, plus a group column
df = (
    counts.drop(columns="gene_name")
    .round()
    .astype(int)
    .T.join(metadata["group"])
)
```
