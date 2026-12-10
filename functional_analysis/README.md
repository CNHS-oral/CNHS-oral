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


Species contribution analysis compares each selected Neisseria, Prevotella or Veillonella species with other contributors to each pathway. It retains the ratios of summed pathway contributions and summed taxonomic abundances across samples. The statistic is pathway share minus taxonomic share. Each of 1,000 bootstrap draws resamples the same sample IDs for both inputs and recomputes both ratios. The same draws are used across species–pathway comparisons.

The 95% interval uses bootstrap percentiles. The approximate two-sided raw p-value is `(1 + sum(abs(bootstrap_difference - observed_difference) >= abs(observed_difference))) / 1001`. Samples are treated as independent sampling units. No multiple-testing correction or significance-based feature selection is applied in this module. Undefined totals, incomplete valid resamples and degenerate bootstrap distributions are identified in the status column; unavailable p-values remain missing. Outputs include both shares, their difference, its interval, raw p-value and the valid resample count. The plot displays the two shares; the interval and p-value concern their difference.
