# Results and figures

This directory contains summary tables and figures from the PRM analysis. The tables summarize digestion variants, retention-window congestion, precursor-list coverage and iRT calibration. Original result exports were produced on 4 September 2026.

## Summary files
- `results/summaries/in_silico_digestion_summary.csv`: four protease / missed-cleavage variants.
- `results/summaries/retention_crowding_summary.csv`: window crowding before/after candidate replacements.
- `results/summaries/precursor_lists_summary.csv`: Top 2 / Top 3 baseline and extended coverage.
- `results/summaries/irt_validation_summary.csv`: observed vs predicted 30-minute retention-time transfer errors.

The full per-protein precursor lists, DIA-NN Parquet reports and raw LC–MS data are not included. The target panel comprised 741 proteins; 596 had candidates in the baseline list and 609 in the extended list.
