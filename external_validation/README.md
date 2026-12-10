# External stomatotype associations

Reference stomatotype centres are calculated over shared genera. External samples are assigned using Chao dissimilarity and a 1.1-fold distance threshold; ambiguous samples remain unassigned. Fisher's exact test estimates the odds ratio for the Prevotella–Veillonella stomatotype versus the Neisseria stomatotype.

## Code

- `external_validation.R`

## Code use

Run from the repository root after preparing synthetic inputs. Synthetic inputs are prepared with `prepare_mock_data.R`. Results are written to `results/All_result_oddratio.csv` and `results/external_stomatotype_assignments.csv`.

The simulated reference abundances and predefined two-type labels are stored in `external_reference_genus.csv` and `external_reference_stomatotypes.csv`. The two communities have distinct taxon occurrence patterns; external cohorts include mixed communities near the assignment boundary.

## Random forest ROC analysis

Run `python external_validation/random_forest_roc.py` from the repository root. Each cohort uses five-fold stratified cross-validation with shuffling (seed 42). Random forests use 500 trees, entropy and seed 13. AUROC is calculated from pooled out-of-fold probabilities. No external outcome is used to define core features.

Genus cohorts use C1A/C1B genus features; species cohorts retain species features. Complete abundance profiles receive CLR transformation with a 1e-9 pseudocount before selecting the available core features. The supplied `external_core_genera.csv` and `external_core_species.csv` contain synthetic module dictionaries, not published module memberships.

The six synthetic examples cover periodontitis at species and genus levels, tooth decay at species level, and head and neck, breast and laryngeal cancers at genus level. Outputs in `results/external_roc/` include AUROC, sample-level fold assignments and probabilities, ROC coordinates, feature dictionaries, settings and a ROC plot. Use `--output-dir` to select another output directory.


## Shotgun stomatotype associations (Figure S19a)

Run `Rscript external_validation/shotgun_associations.R` after stomatotype clustering, or use `run_all.R`. Read the existing shotgun labels from `results/shotgun_stomatotypes.csv` and align them to the synthetic metadata. Fit unadjusted binomial logistic models, `Disease ~ ST`, for MetS, DLD, OB, HTN and T2DM. Each stomatotype is contrasted with the other type. Report odds ratios, Wald 95% confidence intervals and raw two-sided coefficient p-values. The two contrasts are reciprocal views of the same association.

Outputs are `results/FigureS19a_shotgun_OR.csv` and `plots/FigureS19a_shotgun_forest.pdf`. External cohort associations (S19b) use `external_validation.R`; external ROC analysis (S19c) uses `random_forest_roc.py`.
