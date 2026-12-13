# Data provenance

## Field records and marker data

- `data/raw/phenotypes_teo_qtl_2021.xlsx` is the original workbook titled `phenotypes_teo_qtl_2021(6).xlsx`. `Sheet1` contains 185 plant records. The workbook retains the formulas and the legacy column names.
- `data/raw/genotypes.csv` is the author file `genotypes_t_qtls_TEO_only_same_orientation_as_uploaded.csv`. It contains 163 plant IDs and 19,656 marker columns. `AA` designates Teotihuacán homozygotes, `AB` heterozygotes and `BB` Ticumán homozygotes.
- `data/raw/linkage_map.csv` is the author file `gen_map.csv`. It gives marker IDs, linkage-group labels 1–12 and genetic positions in centimorgans. The workflow normalizes marker IDs for R/qtl2, checks the one-to-one match and retains the original IDs in its crosswalk.
- The field join maps integer `plant_ID` to the genotype ID format `<plant_ID>_sorted`. The 163 genotyped plants include one with no matching field record. The remaining 162 have field data. Counts and means use the available observations for each trait. The original workbook contains an additional 23 plant records outside the mapping sample.

The archived intermediate tables document the original analysis. The workbook reconstruction matches their trait names, missing-value masks and numerical values to within the recorded export precision. Minor rounding differences arise from the original CSVs.

## Field coding applied in the manuscript

| Field | Definition |
| --- | --- |
| `alt0`, `alt4`, `rgr` | Initial height, fourth height measurement and the field worksheet's growth variable, respectively. The workbook computes `rgr = (alt4 - alt0) / 45` in cm per day. Height slope uses all available ordered heights `alt0`–`alt4`. |
| `dam5`, `survival` | At the fifth census, 100% damage was assigned to plants classified as dead. In the matched data this applies to 56 plants. Surviving plants may also have a recorded score of 100% after complete defoliation. The historical S5, AUC and damage-slope calculations retain the assigned scores. |
| `adult_ts_fruits` | Legacy name for *Trichobaris soror* **larvae** counted in fruits. There are 55 recorded counts in the matched mapping data. The three `adult_ts_*` variables with numeric day suffixes count *T. soror* adults on leaves. |
| `ratio_*` and `tot_ratio_alkaloids` | The original leaf-chemistry measurement scale is preserved. The total sums the seven measured compounds. The workbook does not establish a physical unit conversion for the numerical values. |
| `wi_fitness` | Total seeds divided by the fixed denominator 16.5. This was the rounded mean for the 185 field plants and is retained when subsetting the genotyped sample. |

## Upstream sequencing and linkage map

The marker calls and linkage map were generated for the previously published Datura study. For upstream sequencing and mapping details, consult De-la-Cruz, Oyama and Núñez-Farfán (2024), *G3*, 14, jkad288. [Paper and data availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849327/)

| Resource | Where to obtain it |
| --- | --- |
| Published ddRAD sequencing | [NCBI BioProject PRJNA663170](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA663170) |
| Chromosome-scale assembly and annotation | [NCBI BioProject PRJNA907288](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA907288) |
| Published supplementary sequencing and mapping data | [GSA Figshare DOI 10.25387/g3.23283128](https://doi.org/10.25387/g3.23283128) |
| Upstream processing and map construction commands | [LinkageMapandQTLanalysis workflow, pinned GitHub commit](https://github.com/icruz1989/LinkageMapandQTLanalysis/blob/26647e1df2a3d1ab053692f250d2c6d886c7362c/WORKFLOW.md) |
| Published genome assembly project | [Datura-stramonium-genome-project](https://github.com/icruz1989/Datura-stramonium-genome-project) |

These upstream resources provide the sequence data and mapping provenance. Both repository runs use the included genotype calls and genetic map.
