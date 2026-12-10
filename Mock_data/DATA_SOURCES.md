# Synthetic input sources and construction

All supplied inputs are simulated. They represent inputs to downstream statistical and machine-learning analyses, not outputs recovered from study participants. Sample sizes, abundances, labels, taxonomic relationships, pathway annotations and effect sizes in these examples do not reproduce the paper. Preparation does not process sequencing reads, infer biological pathways or reconstruct strain phylogenies.

The study-source descriptions below refer to the manuscript Methods and the Supplementary Web Appendix sections named in each entry. Figure references identify the scientific use of an input, rather than a claim that a synthetic plot reproduces that figure. Analysis entry points are listed in [the figure map](../docs/figure_code_map.md).

## Host variables and sequencing summaries

**`metadata.csv` — sample-by-variable table.** In the study, demographic, geographic, socioeconomic and lifestyle variables came from participant assessment; anthropometry, blood pressure and biochemical measurements supplied clinical covariates and metabolic outcomes. These variables support lifestyle clustering (Figure 2 and S14), covariate matching and association analyses (Figure 3 and S15–S17), prediction (S18), variance analysis (S13) and mediation (Figure 5 and S24). Clinical outcome definitions are described in the manuscript and Supplementary Methods, Clinical Definitions of Secondary Outcomes.

Here, age, sex, province, ethnicity, lifestyle indicators, clinical measurements and medication indicators are generated. Additional lifestyle fields are deterministic functions of simulated sample indices and indicators. Height and weight are generated from synthetic sex, age and BMI. MetS, OB, HTN, T2DM and DLD are sampled binary labels, not diagnoses derived from clinical thresholds. The shotgun flag selects a simulated subset. No participant-level clinical classification is implemented.

**`sequencing_16s.csv` and `sequencing_shotgun.csv`.** The study sequencing summaries describe read depth and data yield after laboratory sequencing and quality control (Supplementary Methods, 16S rRNA and Shotgun Metagenomic Sequencing; Bioinformatic Processing and Taxonomic Profiling; Figure S2 and supplementary descriptive tables). The 16S example reports the simulated multinomial library size; shotgun read counts and gigabase yields are random values. They are not sequencing QC reports.

## Taxonomic profiles

**`genus_counts.csv` and `genus_relative.csv`.** The study sampled oral surfaces by swab, extracted DNA using CTAB and sequenced the 16S rRNA V3–V4 region using 341F/806R primers. QIIME 2 (2023.7) processing included paired-read joining with vsearch, quality filtering and Deblur denoising; representative sequences were annotated against SILVA. Taxonomic abundance profiles supplied genus-level stomatotype clustering and microbial descriptions (Figure 1 and S2–S8), network analysis, matching, prediction and host association analyses. See Supplementary Methods, Sample Collection and DNA Extraction; Bioinformatic Processing and Taxonomic Profiling; Unsupervised Clustering and Network Analysis.

Here, gamma-distributed genus weights receive contrasting Neisseria and Prevotella–Veillonella signals. Multinomial sampling creates genus counts and division by sample totals gives relative abundances. These are genus-level example counts, not an ASV sequence table or a rerun of QIIME 2.

**`shotgun_genus_relative.csv`, `species_relative.csv` and `species_counts.csv`.** In the study, the matched shotgun subcohort was sequenced on Illumina NovaSeq X Plus with 150-bp paired-end reads. Clean reads supplied species-level taxonomic profiles; genus-level summaries support comparisons between platforms (Figure S6), shotgun associations (S19a) and species-level analyses (S22). The appendix describes species profiling without specifying a complete executable taxonomic profiling pipeline.

Here, the selected 16S profiles are perturbed and renormalized to create shotgun genus abundances. Each genus is split into two artificial species with proportions 0.65 and 0.35. Species counts are sampled at a fixed total of 100,000 per sample. Names ending in `species_A` or `species_B` are placeholders; these counts are not measured species-specific read assignments.

**`taxonomy.csv` and `genus_taxonomy_fixture.csv`.** Study taxonomy would be obtained from sequence-based taxonomic annotation and its reference taxonomy. `taxonomy.csv` instead records the generated species-to-genus membership. The auxiliary fixture assigns artificial `SIM_family`, `SIM_order` and `SIM_phylum` groups for taxonomic summaries (S2 and S6); these assignments are not biological classifications.

## Functional profiles and biochemical annotations

**`pathway_counts.csv`.** The study annotated shotgun metagenomic functional pathways against MetaCyc (Supplementary Methods, Bioinformatic Processing and Taxonomic Profiling; Figure 4; Table S8). Such profiles are the input to differential pathway analysis, disease associations and mediation (Figures 4–5, S22–S24). Here, Poisson-generated count-like values contain abundance-dependent signals. Some pathway identifiers match those discussed in the study and others have a `SIM-PWY` prefix. Identifier reuse does not make the generated abundance a measured functional profile.

**`pathway_stratified.csv` — `pathway|genus` columns.** The study's genus contribution analyses require functional abundance attributed to the corresponding taxa, rather than taxonomic abundance alone (Figure 4). In the example generator, a total pathway value is multiplied by a genus relative abundance. This allocation supplies a synthetic stratified input; it is not evidence of a genus carrying or expressing that pathway.

**`species_pathway_stratified.csv` — `pathway|species` columns.** Species-level functional contributions in the study require taxonomically stratified shotgun functional profiles (Figure S22); strain-related analyses combine functional profiles with phylogenetic node memberships (S23). Preparation allocates each synthetic genus contribution among its simulated species in proportion to within-genus species abundance. Zero genus abundance gives zero allocation unless a nonzero genus contribution makes the input inconsistent. Downstream analysis reads the prepared table. This arithmetic is a simulation rule, not a species-level functional annotation method.

**`pathway_annotation.csv`.** The biochemical interpretation in Figure 5 and S20 relates pathways to compounds and their biochemical roles, using pathway annotations and pathway–compound relationships. Such relationships require curated pathway definitions; they cannot be inferred from taxonomic abundance. Here, two category names, L-glutamate/L-aspartate and product/substrate roles alternate across pathways. These rows illustrate the mapping-table format only and are not verified MetaCyc pathway–compound relationships. They provide no evidence of metabolite production, consumption or measured metabolite concentration.

## Network and phylogenetic inputs

**`network_fixture/<level>_<stratum>/correlation.tsv` and `pvalues.tsv`.** The study used FastSpar co-abundance estimates, followed by network construction, topological overlap in WGCNA and dynamic tree cutting for core modules C1A/C1B (Supplementary Methods, Unsupervised Clustering and Network Analysis; Figure S9 and S7, S10–S12). The workflow considers provincial and lifestyle strata. These files stand in for the upstream correlation estimates and significance matrices.

The generator uses two artificial feature groups, correlations of 0.65 within groups and -0.5 between groups, and off-diagonal p-values of 0.0005 across three taxonomic levels and six strata. These matrices are constructed directly; FastSpar is not run during synthetic input preparation and their p-values are not estimated from resampling. The separate `network_analysis/run_fastspar.sh` entry records the upstream FastSpar calculation for a prepared subgroup table. Module outputs from them are synthetic demonstrations.

**`trees/*.nwk`.** The study used StrainPhlAn to extract strain-level population structure, reconstructed species-specific phylogenetic trees and parsed them with ape/tidytree. Internal-node disease associations and functional comparisons appear in S21 and S23 (Supplementary Methods, Strain-Level Phylogenetic and Mediation Analyses). Here, `ape::rtree` creates random trees whose tips are simulated shotgun sample IDs. Species names identify example analyses; tree topology, branch lengths and nodes are not sequence-derived strain evidence.

## External-cohort examples

**`external_reference_genus.csv` and `external_reference_stomatotypes.csv`.** Stomatotype transfer requires the reference cohort's genus abundances and previously assigned two-type labels. Figure S19 concerns validation of stomatotype associations in shotgun and external data. The example prepares a separate synthetic reference population with two community patterns and structural zeros; it does not export original CNHS samples. Downstream analysis forms two reference centers on shared genera and assigns external samples using Chao distances and the distance-ratio rule.

**`external_cohorts.csv` and `external_genus/*.csv`.** Real external analyses require each study's processed genus abundances and case/control annotations. The examples contain synthetic disease labels, two community types and mixed profiles. They demonstrate assignment and Fisher odds-ratio calculations, not validation in the named real cohorts. Unassigned ambiguous samples remain distinguishable from the two assigned types.

**`external_roc_studies.csv` and `external_roc/` profiles.** The ROC analysis in Figure S19c concerns discrimination of external disease outcomes using microbiome features. The supplied examples contain six synthetic cohorts; species cohorts retain species-level features and genus cohorts retain genus-level features. Random-forest performance is evaluated within each example cohort using stratified five-fold out-of-fold predictions. This is not frozen-model transfer from the CNHS metabolic prediction model, and synthetic AUROCs are not estimates of clinical performance.

**`external_core_genera.csv` and `external_core_species.csv`.** Core-feature input dictionaries correspond conceptually to C1A/C1B membership from the study's network/module analysis (S9–S12) and its use as predictive features. The supplied dictionaries are predefined synthetic memberships, not published module assignments or modules recovered from these external cohorts. Species membership retains the species level; it does not turn a genus profile into measured species abundances.

## Preparation and interpretation

`prepare_mock_data.R` creates inputs independently of downstream analysis. Existing files require explicit `--overwrite` before replacement. CSV/TSV files remain machine-readable; source explanations are kept here and beside the generating code. `DATA_NOTICE.txt` identifies synthetic data, and the network directory carries its own notice. All resulting statistical tests, model scores and plots describe simulated inputs only.

## Compound relationship tables

`pathway_compound_links.csv` separates pathway IDs, compound IDs and biochemical role fields; `compound_names.csv` maps compound IDs to display names. The study pathway/compound analysis uses database relationship and name tables before summarising compound occurrence and disease association (Figure 5a and S20). These example tables are generated from the synthetic annotation table, with an additional artificial intermediate. No relationship in them is validated biochemical evidence. `compound_mapping.R` performs the ID joins and frequency summaries on these prepared inputs.
