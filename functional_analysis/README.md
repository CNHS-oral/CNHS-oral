# Functional pathway analyses

Use ANCOM-BC with count-like synthetic input and report natural-log coefficients on the log2 scale. Figure 4 uses FDR < 0.05 and absolute log2 fold change > 0.5. Use the supplied synthetic genus contributions and pathway annotations.

## Code

- `differential_abundance.R`
- `pathway_mapping.R`
- `species_pathways.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

Species participation uses `Mock_data/species_pathway_stratified.csv`, with sample rows and `pathway|species` columns.

For Prevotella, Veillonella and Neisseria, pathway contributions are compared with all other genera within the same samples using paired, one-sided Wilcoxon tests (greater). Report log2 ratios of mean contributions and Holm-adjusted p-values within each focal genus.

## Compound relationships

`compound_mapping.R` joins pathway–compound IDs and substrate/intermediate/product roles to compound names. It counts relationship occurrences and joins the MetS pathway association z-scores and formal screening results. Outputs include all annotated relationships, compound frequencies and selected-pathway flow plots. Supplied relationship and name tables are synthetic. Frequency and association direction support descriptive prioritisation; biological relevance requires interpretation and is not assigned by this script.
