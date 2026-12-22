# PXD075261 / MTBLS14016 - Sepsis serum proteome and metabolome

Serum proteomics and metabolomics of the same 45 sepsis patients, from:

> He J, Luo S, Xu W, Chen Y, Liu G, Tang J, Yang Y, Zhao B, Ma L, Sheng H, Mao E.
> Serum proteomic profiling of sepsis patients reveals a protein-based diagnostic model,
> with metabolomic insights into carbapenem-resistant Klebsiella pneumoniae infection.
> Front Immunol. 2026;17:1818068.
> [doi:10.3389/fimmu.2026.1818068](https://doi.org/10.3389/fimmu.2026.1818068)
> (open access, CC BY 4.0)

| Group  | n   | Description                                                | Sample IDs       |
| ------ | --- | ---------------------------------------------------------- | ---------------- |
| `Con`  | 15  | sepsis, all microbiological cultures negative              | `Con1`-`Con15`   |
| `CSKP` | 15  | sepsis with carbapenem-susceptible _Klebsiella pneumoniae_ | `KP1`-`KP15`     |
| `CRKP` | 15  | sepsis with carbapenem-resistant _Klebsiella pneumoniae_   | `CRKP1`-`CRKP15` |

|                | Proteomics                                                                                    | Metabolomics                                                               |
| -------------- | --------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------- |
| Repository     | [PXD075261](https://www.iprox.cn//page/SCV017.html?query=PXD075261) (ProteomeXchange / iProX) | [MTBLS14016](https://www.ebi.ac.uk/metabolights/MTBLS14016) (MetaboLights) |
| Instrument     | timsTOF Pro (Bruker)                                                                          | QTRAP 6500 (SCIEX)                                                         |
| Acquisition    | diaPASEF (data-independent)                                                                   | widely targeted MRM, positive and negative ionisation                      |
| Processing     | DIA-NN 1.9.2, library-free, MaxLFQ                                                            | vendor MRM peak integration                                                |
| Features       | 1,458 protein groups                                                                          | 1,073 named metabolites                                                    |
| Pooled QC runs | 3 (`QC_pool1`-`QC_pool3`)                                                                     | 6 (`QC01`-`QC06`)                                                          |

The tables were curated from the public deposits for the
[DSP multi-omics workshop](https://github.com/biosustain/dsp_multiomics_workshop) and the
[multi-omics analysis course](https://github.com/Multiomics-Analytics-Group/course_multi-omics_analysis)
(`bin/build_curated_data.py`, `bin/build_sdrf.py` there) and copied unchanged. Sample
identifiers are harmonised across both layers (DIA-NN originally wrote `CPKP` for `CRKP`).
Used in the API example
[Similarity Network Fusion](https://analytics-core.readthedocs.io/en/latest/api/network_analysis/snf_integration.html).

```python
from pathlib import Path

import pandas as pd

# read from local folder if it exists, otherwise directly from GitHub
local_dir = Path("example_data/PXD075261_MTBLS14016")
github_url = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/"
    "main/example_data/PXD075261_MTBLS14016"
)
base = local_dir if local_dir.is_dir() else github_url

proteins = pd.read_csv(f"{base}/protein_groups_matrix.tsv", sep="\t")
metabolites = pd.read_csv(f"{base}/metabolite_matrix.tsv", sep="\t")
metadata = pd.read_csv(f"{base}/sample_metadata.tsv", sep="\t", index_col="sample_id")
```

## Files

All files are tab-separated. The two abundance matrices have features in rows and
samples in columns, with untransformed intensities (not log-transformed, missing values
left empty).

| File                                | Contents                                                                                                                                                         |
| ----------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `protein_groups_matrix.tsv`         | 1,458 protein groups x 48 runs (45 patients + 3 QC), MaxLFQ intensities; annotation columns `protein_group`, `protein_names`, `genes`, `description`             |
| `metabolite_matrix.tsv`             | 1,073 metabolites x 51 injections (45 patients + 6 QC), MRM peak areas; annotation columns `metabolite`, `formula`, `q1_mz`, `adduct`, `ion_mode`                |
| `metabolite_annotation.tsv`         | compound class, formula, CAS, PubChem, HMDB, ChEBI, METLIN, KEGG compound and KEGG pathway map for 415 metabolites                                               |
| `sample_metadata.tsv`               | 45 patients x 28 columns: `group` (`Con`, `CSKP`, `CRKP`), sex, age, BMI, 15 laboratory values (e.g. `c_reactive_protein`, `procalcitonin`), comorbidities (0/1) |
| `published_integrated_pathways.tsv` | the article's joint proteome and metabolome pathway analysis (3 pathways)                                                                                        |
| `PXD075261.sdrf.tsv`                | SDRF metadata of the proteomics runs                                                                                                                             |

## Things to know

- **Missing values:** about 27 % of the patient values are missing in the proteomics
  matrix and about 5 % in the metabolomics matrix.
- **Shared metabolite values:** isomers measured with the same MRM transition have
  identical values, so 284 metabolite rows share their values with at least one other row.
- **Metabolite names:** 27 names contain mis-encoded Greek letters from the vendor
  export, e.g. `¦Ã-Glu-Gln` for γ-Glu-Gln.
- **Acquisition order is confounded with group:** all `Con` samples were measured first,
  then all `CSKP`, then all `CRKP`. Instrument drift cannot be separated from group
  differences.
