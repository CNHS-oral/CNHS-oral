# Synthetic inputs

These inputs demonstrate downstream analysis methods only. See [Input sources and construction](DATA_SOURCES.md) for the upstream analyses used in the study, the corresponding paper figures and the construction of each synthetic input.

The input tables contain generated microbiome abundances, covariates and directly sampled binary labels. Clinical outcome classification is not part of the generator.

## Preparation

Run from the project root after installing R dependencies:

```sh
Rscript prepare_mock_data.R
```

Existing generated data files are preserved unless `--overwrite` is supplied. `Rscript prepare_mock_data.R --overwrite` generates inputs in a staging directory and replaces corresponding synthetic input files. The analysis entry point uses existing inputs.

Preparation writes `*.csv`, `DATA_NOTICE.txt`, `trees/*.nwk` and `network_fixture/*/*.tsv` in this directory. The preparation entry point runs `generate_mock_data.R`, `generate_auxiliary.R`, `generate_species_pathways.R`, `generate_external.R`, `generate_external_roc.R` and `../network_analysis/generate_network_fixture.R`. External cohort profiles are also written under `external_genus/` and `external_roc/`.

Species-stratified synthetic pathway abundances are prepared by `generate_species_pathways.R` and stored in `species_pathway_stratified.csv` (`pathway|species` columns). Genus contributions are allocated by within-genus species abundance.

External validation uses a separate synthetic reference community table and two-type label table. External cohorts include both community types and mixed profiles.

`generate_external_roc.R` prepares six synthetic prediction cohorts and predefined synthetic C1A/C1B dictionaries. Species cohorts retain species abundances. These dictionaries demonstrate the input format and do not represent published core memberships.

`generate_compound_links.R` prepares `pathway_compound_links.csv` and `compound_names.csv`. Their IDs, names and substrate/intermediate/product relationships demonstrate the input schema for compound mapping; they are synthetic annotations.
