# Entry-point inputs and outputs

All paths are relative to the repository root. Analysis treats Mock_data as read-only. Same-named generated result, plot, model and log files are replaced on rerun. Synthetic inputs are replaced only through prepare_mock_data.R --overwrite. Internal generators are invoked by that preparation entry point. config.R, common.R and model.py provide configuration or library definitions.

| Entry point | Inputs | Outputs | Prerequisites |
|---|---|---|---|
| `Mock_data/generate_auxiliary.R` | generated Mock_data metadata and genus table | Mock_data/genus_taxonomy_fixture.csv; trees/*.nwk | Internal preparation step only |
| `Mock_data/generate_mock_data.R` | config.R | Mock_data phenotype, abundance, sequencing and pathway tables | Internal preparation step only |
| `association_analysis/combine_repeats.R` | results/matched_associations_all_repeats.csv; Mock_data abundance column dictionaries | results/matched_associations_formal.csv | 50-repeat association outputs |
| `association_analysis/host_feature_associations.R` | Mock_data metadata/abundance; results/matched/MetS_*.csv | results/host_feature_associations_all_repeats.csv; host_feature_association_summary.csv; plots/Figure3_4b_S21_host_*.pdf | Matching |
| `association_analysis/matched_associations.R` | Mock_data metadata and abundance tables; results/matched/*.csv | results/matched_associations_all_repeats.csv; matched_association_summary.csv; matched_associations_formal.csv; plots/Figure3_4b_S21_*.pdf | Matching; invokes combine_repeats.R |
| `association_analysis/stomatotype_associations.R` | Mock_data/metadata.csv; results/stomatotypes.csv | results/Figure2b_host_associations.csv; Figure2c_disease_OR.csv; plots/Figure2c_forest.pdf | Stomatotypes |
| `association_analysis/unmatched_associations.R` | Mock_data metadata and genus table; results/matched_associations_formal.csv | results/unmatched_associations.csv; FigureS16_S17_method_comparison.csv; plots/FigureS17_unmatched.pdf | Formal matched screening |
| `external_validation/external_validation.R` | Mock_data/external_cohorts.csv; external_genus/*.csv; external_reference_genus.csv; external_reference_stomatotypes.csv | results/All_result_oddratio.csv; external_stomatotype_assignments.csv | Chao centre assignment and Fisher test |
| `functional_analysis/differential_abundance.R` | Mock_data count tables; results/stomatotypes.csv; shotgun_stomatotypes.csv | results/ANCOMBC_*.csv and *.rds; Figure4b_genus_contributions.csv; FigureS22_pathway_participation.csv; plots/*volcano.pdf | Stomatotypes |
| `functional_analysis/pathway_mapping.R` | Mock_data/pathway_annotation.csv; results/ANCOMBC_pathway.csv | results/Figure5a_S20_pathway_metabolites.csv; plots/Figure5a_S20_pathway_map.pdf | ANCOM-BC |
| `functional_analysis/species_pathways.R` | Mock_data species/pathway/stratified tables and taxonomy; results/matched_associations_formal.csv | results/FigureS22_species_participation.csv; plots/FigureS22_species_participation.pdf | Formal matched screening |
| `health_disease_prediction/benchmark.py` | Mock_data metadata/genus; results prediction partitions, stomatotypes, feature selection and core_modules.csv | results/FigureS18_benchmarks.csv; plots/FigureS18_benchmarks.pdf | Training with core modules |
| `health_disease_prediction/explain_stomatotype.py` | Mock_data/genus_relative.csv; results/stomatotypes.csv | results/FigureS5_SHAP.csv; all_shap_values.csv; FigureS5_out_of_fold.csv; FigureS5_settings.json; plots/FigureS5_*.pdf | Five-fold RF500 and test-fold SHAP |
| `health_disease_prediction/predict.py` | --bundle schema/weights; --genus CSV; --host CSV | --output/classification.csv; --output/regression.csv | Saved bundle; outputs replace same-named files |
| `health_disease_prediction/train.py` | Mock_data metadata and genus table; optional results/core_modules.csv | results/bundle_*/weights.pt and schema.json; feature_sets.json; prediction_*.csv/json; predictions_*.csv; regression_*.csv; FigureS18_AUROC.csv; plots/FigureS18_ROC.pdf | Prepared inputs; optional core modules |
| `install_dependencies.R` | package repositories; CNHS_R_LIBRARY | Rlibrary/ or CNHS_R_LIBRARY | Internet access; installs missing packages |
| `lifestyle_analysis/lifestyle.R` | Mock_data/metadata.csv | results/lifestyle*.csv; plots/Figure2a_S14_lifestyle.pdf | Prepared inputs |
| `matching_analysis/matching.R` | Mock_data/metadata.csv | results/matched/*.csv; results/balance_before_*.csv | Prepared inputs |
| `mediation_analysis/mediation.R` | Mock_data metadata, genus, pathway and stratified tables | results/mediation_cache/*.rds; mediation_all.csv; Figure5b_mediation.csv; FigureS24_mediation.csv; logs/mediation_workers.log | Prepared inputs; cached models reused by content key |
| `microbiome_clustering/dmm.R` | Mock_data/genus_counts.csv; results/stomatotypes.csv | results/DMM_*.csv | Stomatotypes |
| `microbiome_clustering/stomatotypes.R` | Mock_data genus/shotgun/species tables | results/clustering_CH.csv; PAM_model_selection.csv; stomatotypes.csv; shotgun_stomatotypes.csv; cluster_stability.csv; kmeans_pam_jaccard.csv; UMAP.csv; cross_platform_concordance.csv; plots/Figure1b_UMAP.pdf; FigureS3_PCoA.pdf | Prepared inputs |
| `microbiome_description/rarefaction.R` | Mock_data/genus_counts.csv | results/rarefaction*; plots/FigureS2_rarefaction.pdf | Prepared inputs |
| `microbiome_description/summary_tables.R` | Mock_data metadata, sequencing and abundance tables | results/TableS1.csv through TableS10.csv; plots/FigureS1_prevalence.pdf | Prepared inputs |
| `microbiome_description/taxonomic_profiles.R` | Mock_data/genus_relative.csv; genus_taxonomy_fixture.csv; results/stomatotypes.csv | results/taxonomic_profiles_*.csv; FigureS2_accumulation.csv; plots/FigureS2_*.pdf; FigureS6_*.pdf | Stomatotypes |
| `microbiome_variance/variance.R` | Mock_data/metadata.csv; genus_relative.csv | results/FigureS13_individual_adonis.csv; FigureS13_forward_RDA.csv; forward_RDA.rds | Prepared inputs |
| `network_analysis/generate_network_fixture.R` | Mock_data genus/species relative abundance | Mock_data/network_fixture/*/*.tsv | Internal preparation step only |
| `network_analysis/modules.R` | Mock_data/network_fixture/*/*.tsv | results/network_*.csv; core_modules.csv; FigureS12_metrics_*.csv; plots/network_*.pdf | Prepared network fixtures |
| `plots/assemble_figures.R` | results analysis CSV tables; Mock_data metadata/genus | plots/Figure*.pdf | Upstream R analysis tables |
| `plots/association_heatmaps.R` | results/matched_association_summary.csv; host_feature_association_summary.csv | plots/Figure3_4b_S21_*.pdf | Matched and host-feature summaries |
| `prepare_mock_data.R` | config.R; preparation generators | Mock_data/*.csv; DATA_NOTICE.txt; trees/*.nwk; network_fixture/*/*.tsv | R dependencies; --overwrite required for existing generated inputs |
| `run_all.R` | prepared Mock_data; config.R | results/*; plots/*.pdf; logs/* | Prepared inputs; runs R analysis modules in listed order |
| `strain_analysis/strain_models.R` | Mock_data/metadata.csv; trees/*.nwk | results/FigureS21_strain_associations.csv; results/itol_node_annotations.tsv; plots/FigureS21_S23_*.pdf | Prepared trees |
| `strain_analysis/strain_pathways.R` | Mock_data trees, metadata and pathway table; results/FigureS21_strain_associations.csv | results/FigureS23_strain_pathway_comparisons.csv; plots/FigureS23_strain_pathways.pdf | Strain-node models |
| `tests/mediation_smoke.R` | Mock_data and generated results required by the test | Console validation messages; mediation smoke test creates no result table | Run the corresponding analyses first |
| `tests/test_bundle.py` | Mock_data and generated results required by the test | Console validation messages; mediation smoke test creates no result table | Run the corresponding analyses first |
| `tests/test_combination.R` | Mock_data and generated results required by the test | Console validation messages; mediation smoke test creates no result table | Run the corresponding analyses first |
| `tests/validate.R` | Mock_data and generated results required by the test | Console validation messages; mediation smoke test creates no result table | Run the corresponding analyses first |
| `tests/validate.py` | Mock_data and generated results required by the test | Console validation messages; mediation smoke test creates no result table | Run the corresponding analyses first |
| `tests/test_heatmap.R` | synthetic matrices created in memory | plots/test_heatmap_*.pdf; console messages | R graphics |

`Mock_data/generate_species_pathways.R` runs during `prepare_mock_data.R`. It reads species relative abundances, genus-stratified pathways and taxonomy, and writes `Mock_data/species_pathway_stratified.csv`. `functional_analysis/species_pathways.R` reads this prepared input without modifying it.

`Mock_data/generate_external.R` prepares external metadata and genus tables during `prepare_mock_data.R`.

| Entry | Inputs | Outputs | Method |
| --- | --- | --- | --- |
| `Mock_data/generate_external_roc.R` | simulated reference and external genus tables | Mock_data/external_roc/*.csv; external_roc_studies.csv; external_core_genera.csv; external_core_species.csv | Internal preparation step |
| `external_validation/random_forest_roc.py` | external_roc study manifest, abundance and metadata tables, core dictionaries | results/external_roc/ | Stratified five-fold random forest |

Matched association analysis also exports `VIF_<level>_<outcome>.csv` when pruning is evaluated and `adjustment_<level>_<outcome>.csv`. Functional analysis exports `genus_pathway_contribution_tests.csv`.


| Entry | Inputs | Outputs | Prerequisites |
| --- | --- | --- | --- |
| `network_analysis/run_fastspar.sh` | FastSpar-format subgroup TSV; new output directory | median_correlation.tsv; median_covariance.tsv; pvalues.tsv; bootstrap_counts/; bootstrap_correlation/ in the selected directory | Bash, FastSpar and GNU Parallel; separate from run_all.R |


| Entry | Inputs | Outputs | Prerequisites |
| --- | --- | --- | --- |
| `external_validation/shotgun_associations.R` | Mock_data/metadata.csv; results/shotgun_stomatotypes.csv | results/FigureS19a_shotgun_OR.csv; plots/FigureS19a_shotgun_forest.pdf | Stomatotype clustering; unadjusted binomial models |

| Entry | Inputs | Outputs | Prerequisites |
| --- | --- | --- | --- |
| `Mock_data/generate_compound_links.R` | synthetic pathway_annotation.csv | Mock_data/pathway_compound_links.csv; compound_names.csv | Internal preparation |
| `network_analysis/module_comparisons.R` | network modules/edges/metrics; abundances; stomatotype/LC labels | results/core_module_*.csv; core_genus_overlap.csv; plots/core_*.pdf; FigureS12_*_degree/betweenness.pdf | Network, lifestyle and stomatotype analysis |
| `functional_analysis/compound_mapping.R` | compound links/names; matched summary/formal tables | results/FigureS20_compound_*.csv; plots/FigureS20_compound_flow.pdf | Matched associations |
| `strain_analysis/strain_panels.R` | trees; node and pathway results; metadata/pathway abundances | results/strain_node_case_control_counts.csv; plots/annotated_tree_*.pdf; FigureS23_panels_*.pdf | Strain models and pathway comparison |
| `plots/clustering_panels.R` | UMAP.csv; stomatotypes.csv; PAM_clusters.csv; DMM_clusters.csv | plots/FigureS4_algorithm_UMAP.pdf | Three clustering methods |

Lifestyle analysis also writes retained-sample flags and sex-specific percentile thresholds. Excluded samples have no LC assignment. Clustering writes PAM_clusters.csv for the shared-embedding panels.
