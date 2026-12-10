# Microbiome-phenotype associations

Fit ordinary least-squares models to CLR abundances within each of 50 matched cohorts. Apply VIF filtering to covariates and BH adjustment within each level, disease and repeat.

`matched_associations_all_repeats.csv` contains individual fits. `matched_association_summary.csv` contains median effects, `median_FDR_descriptive`, `exploratory_stable` and significant fractions. The exploratory screen uses median BH-adjusted p < 0.05.

`combine_repeats.R` computes min(1, twice the median raw p-value) over 50 scheduled repeats. Non-estimable repeats contribute p=1. BY adjustment uses a single family of all assay-level, feature and disease combinations. `matched_associations_formal.csv` records `combined_p`, `formal_FDR`, valid-repeat counts and `formal_selected`. Downstream selection uses formal_FDR < 0.05. Validity assumes valid component p-values for the intersection null across matched analyses.

Run modules in `run_all.R` order. Inputs and outputs are listed in `docs/input_output.md`.

Unmatched genus models use within-outcome BH adjustment. Formal matched screening uses the joint BY family described above.

Residual covariates are screened from repeated balance tests. VIF pruning uses the maximum across all 50 matching repeats and retains one adjustment-column set per outcome and assay level. The disease indicator is protected from removal.
