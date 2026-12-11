# Cryptic-Chronicles

Collaborative research project initiated during the 2026 Reef Life Survey (RLS)
Data Workshop, led by Paul Day. The project investigates temporal changes in
cryptobenthic reef fish assemblages across the Great Barrier Reef and Rottnest
Island using RLS datasets. No data or analyses are included yet.

## Repository structure

```text
data/          Raw, processed, and metadata files
scripts/       Reusable R scripts
outputs/       Generated figures, tables, and model outputs
manuscript/    Publication manuscript files
docs/          Supporting project documentation
run_analysis.R Analysis entry point
```

Run `Rscript run_analysis.R` from the repository root to use the analysis
entry point. Keep paths relative to the project root and use lower snake case
for new file names. Do not commit restricted data or large generated model
outputs.
