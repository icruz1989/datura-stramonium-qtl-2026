# Datura stramonium QTL analysis

Reproducibility files for **Herbivore load and leaf damage in Datura stramonium have distinct genomic associations and contrasting links to reproduction**, by Ivan M. De-la-Cruz and Juan Núñez-Farfán. The analysis uses an F₂ family exposed to natural herbivory in Teotihuacán, Mexico.

The package includes the field workbook, individual genotype calls, genetic map, runnable analysis, original scripts, archived outputs, and the figure files used in the manuscript draft. The workflow starts at the field measurements and previously generated marker calls. The upstream resource links identify the published sequencing and map construction data. [Data provenance](docs/data_provenance.md)

## Rebuild the manuscript tables

Use Python 3.12 in a virtual environment. Run these commands from the extracted repository directory.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py --mode archived
```

In PowerShell, use `.venv\Scripts\Activate.ps1` for the activation step. If the launcher for Python 3.12 is `python3.12` or `py -3.12`, use it to create the environment.

The archived run rebuilds the field phenotypes and marker QC, then starts the regional analyses from the stored genome-scan maxima, permutation evidence and regional genotype calls. It regenerates Table S1, the figure data, the inheritance and parental-contrast tables, the seven fitness models, and the 10,000-draw positional randomization. It writes to `build/archived/` and checks the results against the manuscript inputs. [Rebuilt manuscript results](results/manuscript)

## Recompute the genome scans

Install R and the mapping dependencies. The checked environment used R 4.5.0 and R/qtl2 0.46. The scan is computationally intensive. Choose a core count appropriate for the machine.

```bash
Rscript --vanilla analysis/install_r_dependencies.R
python run.py --mode genome --cores 6 --permutations 1000
```

Use `--permutations 0` to check the deterministic scans and hard genotype calls using the archived significance tiers. Add `--permutation-scope primary-qtl` to recompute thresholds only for day-15 damage and day-45 herbivore load while retaining archived evidence for the other traits. Use `--out PATH` to keep each run in a separate directory. A run writes the inputs, scan traces if requested, tables, and `verification.json`. The verification file appears after the cross-checks pass.

The original genome scans used 1,000 permutations per phenotype. Their scripts did not record a random seed. The repository preserves those archived results and specifies seeds for new runs. Monte Carlo thresholds can differ between runs. The separate positional test uses the same 42 profiles and PCG64 seed 260804 as the revised manuscript. [Analysis details](docs/analysis_details.md)

## Find the files

| Location | Contents |
| --- | --- |
| [`data/raw/`](data/raw) | Field workbook, 163 plants' marker calls and map positions |
| [`data/reference/`](data/reference) | Archived analysis inputs and outputs used for cross-checks |
| [`analysis/`](analysis) | Executable Python and R workflow |
| [`results/`](results) | Verified numerical outputs with run metadata |
| [`archive/original-code/`](archive/original-code) | Authors' original analysis and plotting scripts |
| [`archive/original-outputs/`](archive/original-outputs) | Original exports and exploratory results for provenance |
| [`archive/figures/`](archive/figures) | PDFs embedded in the supplied manuscript and supplement, plus archived design sources |

See the [data dictionary](docs/data_dictionary.csv), [figure and result index](docs/result_index.md), and [input manifest](docs/source_manifest.csv). The figure PDFs preserve the draft artwork. Consult the result index for panel labels and plotted values to reconcile with the corrected tables when preparing the figures for submission.

## Cite

De-la-Cruz, I. M. and J. Núñez-Farfán. *Herbivore load and leaf damage in Datura stramonium have distinct genomic associations and contrasting links to reproduction*. Manuscript in preparation. See [CITATION.cff](CITATION.cff).
