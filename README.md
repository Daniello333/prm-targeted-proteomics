# PRM Targeted Proteomics

**Peptide and precursor selection for targeted LC–MS/MS · MSc research · R**

[![R helper checks](https://github.com/Daniello333/prm-targeted-proteomics/actions/workflows/test.yml/badge.svg)](https://github.com/Daniello333/prm-targeted-proteomics/actions/workflows/test.yml)

This project develops candidate peptide lists for parallel reaction monitoring (PRM) from a panel of **741 human proteins**. It combines in-silico digestion with DIA-NN identification evidence, fragment-ion quality and chromatographic retention times.

## Workflow

| Stage | Script | Analysis |
| --- | --- | --- |
| 1 | [`01_przygotowanie_fasta_i_trawienie_in_silico.R`](scripts/01_przygotowanie_fasta_i_trawienie_in_silico.R) | FASTA preparation, trypsin/Lys-C digestion and sequence filters |
| 2 | [`02_kryteria_doswiadczalne_DIA_NN.R`](scripts/02_kryteria_doswiadczalne_DIA_NN.R) | DIA evidence, peptide criteria and fragment scoring |
| 3 | [`03_listy_peptydowo_prekursorowe.R`](scripts/03_listy_peptydowo_prekursorowe.R) | Baseline Top 2 and Top 3 candidate lists |
| 4 | [`04_okna_retencji_i_propozycje_zamian.R`](scripts/04_okna_retencji_i_propozycje_zamian.R) | Retention-window crowding and peptide substitutions |
| 5 | [`05_kalibracja_iRT_i_listy_rozszerzone.R`](scripts/05_kalibracja_iRT_i_listy_rozszerzone.R) | iRT calibration and extended lists using 60-minute evidence |

### Data flow

```mermaid
flowchart TD
  A[Human FASTA + target panel] --> B[In-silico digestion and peptide filters]
  B --> C[Match DIA-NN identification evidence]
  D[DIA-NN 30- and 60-minute reports] --> C
  C --> E[Rank peptide and precursor candidates]
  E --> F[Assess retention-window crowding]
  E --> G[iRT calibration and retention-time transfer]
  F --> H[Baseline PRM candidate lists]
  G --> I[Extended PRM candidate lists]
  H --> I
```
## Results

The baseline lists covered **596 of 741 proteins**. Incorporating qualifying evidence from 60-minute gradients increased coverage to **609 proteins**, adding 13 proteins.

| Candidate list | Baseline peptides | Extended peptides |
| --- | ---: | ---: |
| Top 2 | 1,087 | 1,129 |
| Top 3 | 1,493 | 1,563 |

Of the 70 additional peptides in the extended Top 3 list, 32 required a predicted 30-minute retention time; the other 38 had observed 30-minute RT.

The iRT transfer analysis used **4,033 shared peptides** and reported:

| MAE | RMSE | 95th-percentile absolute error | R² |
| ---: | ---: | ---: | ---: |
| 0.3328 min | 0.4235 min | 0.8943 min | 0.9970 |

These are within-dataset transfer results; accuracy on other chromatographic systems has not been established.

![Observed and predicted retention time](results/figures/rt_predicted_vs_observed.png)

![Candidate-list protein coverage](results/figures/precursor_list_coverage.png)

Additional plots and summary tables are available under [`results/`](results/).

## Running the analysis

The pipeline uses R with `tidyverse`, `readxl`, `openxlsx`, `ggplot2`, `arrow` and `scales`. Scripts are executed sequentially from **01 to 05** in a shared working directory.

Required external inputs:

1. Human reference proteome FASTA including iRT standards.
2. Excel spreadsheet listing the 741 target proteins.
3. Four DIA-NN Parquet exports (`--export-quant`): two 30-minute and two 60-minute runs.

Exact historical filenames and the dependencies between stages are described in [`docs/README.txt`](docs/README.txt) and [`docs/WEJSCIA_DO_PIPELINE.txt`](docs/WEJSCIA_DO_PIPELINE.txt). Each stage writes its own output directory and reads results from preceding stages.

The original DIA-NN reports, FASTA and target-panel spreadsheet are not distributed here. **An end-to-end rerun therefore requires those external inputs**; the included R checks cover selected utility functions rather than the complete pipeline.

For a **base-R demonstration without external data**, run:

```bash
Rscript examples/demo_prm_methods.R
```

This example illustrates sequence digestion, precursor m/z calculation and iRT transfer using synthetic inputs. It does not reconstruct experimental rankings or candidate lists. To check the helper functions, run `Rscript test_selected_prm_methods.R`.

## Interpretation

Coverage refers to proteins for which peptide candidates passed the selection criteria; it is not analytical sensitivity. The resulting precursor lists support PRM method development but are not experimentally validated scheduled assays. Skyline review and instrument-level validation are still required.

**Author:** Daniel Drabik · Jagiellonian University
