# CNHS-oral

By: Yue Fan, Shibo Chen, Yaoda Hu, Chunhao Li, Yang Su, Xin Xia, Ruiming Zhong, Fangxu Yan, Shuwen Guan, Zijun Yue, Xiaoli Zhu, Yingying Zhu, Wenwen Diao, Shuting Yu, Huijing He, Cheng Zhang, Zhiwei Leng, Jun Wang, Xiao Zhang, Guangliang Shan and Xingming Chen.

## China National Health Survey oral microbiome study

**Oral Microbiome Profiling in the China National Health Survey (CNHS): A Population-Based Cohort Study Using 16S rRNA Gene V3-V4 Amplicon and Shotgun Metagenomic Sequencing (Peking Union Medical College Hospital)**

This repository demonstrates downstream analysis methods for the CNHS oral stomatotype and metabolic phenotype study using only simulated data. Generated results illustrate the analysis process; they are not the published findings or a reproduction of the original cohort.

The examples use synthetic microbiome profiles, covariates and outcome labels. Participant data, clinical outcome classification and raw sequencing pipelines are not included.

### Contents

- [Supporting data](Mock_data/)
- [Microbiome clustering](microbiome_clustering/)
- [Description of the microbiome](microbiome_description/)
- [Lifestyle clustering](lifestyle_analysis/)
- [Covariate matching](matching_analysis/)
- [Microbiome–phenotype associations](association_analysis/)
- [Functional pathway analyses](functional_analysis/)
- [Core microbial modules](network_analysis/)
- [Microbiome variance explained by host factors](microbiome_variance/)
- [Microbial signatures of metabolic phenotypes](health_disease_prediction/)
- [Statistical mediation](mediation_analysis/)
- [Strain-level associations](strain_analysis/)
- [Synthetic external-cohort examples](external_validation/)
- [Supporting R scripts](r_scripts_library/)
- [Figure assembly](plots/)

Input origins, synthetic construction and links to the paper figures are described in [Synthetic input sources](Mock_data/DATA_SOURCES.md).

### Supporting data

- **Mock phenotypes and microbiome data:** The `Mock_data/` folder contains simulated phenotypes, microbiome abundances and supporting input tables for testing the downstream analysis code in this repository. The default example contains 600 amplicon and 240 shotgun samples. Binary outcome labels are sampled directly; clinical classification and MetS derivation are not implemented.
- **CNHS oral microbiome sequencing data:** The study GSA accession is [CRA050844](https://ngdc.cncb.ac.cn/gsa/browse/CRA050844). See the accession record for available sequencing data and access information.

Code: [`Mock_data/`](Mock_data/).

### Microbiome clustering

Compare k-means, PAM and DMM, evaluate CH scores and bootstrap stability, and display UMAP and Bray-Curtis PCoA. Descriptive clustering uses the example cohort; predictive clustering is fitted separately on training samples.

Code: [`microbiome_clustering/`](microbiome_clustering/).

### Description of the microbiome

Summarise synthetic taxa, sequencing depth and host variables; construct rarefaction and taxonomic composition plots. Synthetic taxonomic hierarchies are format examples.

Code: [`microbiome_description/`](microbiome_description/).

### Lifestyle clustering

Filter smoking and drinking amounts within sex-specific 1st–99th percentile limits, and tea amount within the male subgroup. Standardise 14 lifestyle variables and fit three k-means groups with seed 123, nstart=25 and iter.max=50. Numeric clusters 1, 2 and 3 map to LC3, LC2 and LC1. Labels identify the fixed partition; synthetic profiles need not reproduce the observed lifestyle patterns.

Code: [`lifestyle_analysis/`](lifestyle_analysis/).

### Covariate matching

Select one control at random from the five nearest available controls, without replacement, over 50 seeds. 

Code: [`matching_analysis/`](matching_analysis/).

### Microbiome–phenotype associations

Fit covariate-adjusted linear models to CLR abundances and logistic models to binary outcomes. Apply VIF filtering and BH adjustment within the explicitly coded test families. Preserve complete case-control pairs when restricting to shotgun samples. Export repeat-specific estimates, exploratory median-BH screening and formal merged-p-value screening.

Code: [`association_analysis/`](association_analysis/).

### Functional pathway analyses

Use ANCOM-BC with count-like synthetic input and report natural-log coefficients on the log2 scale. Figure 4 uses FDR < 0.05 and absolute log2 fold change > 0.5. Use the supplied synthetic genus contributions and pathway annotations.

Code: [`functional_analysis/`](functional_analysis/).

### Core microbial modules

Analyse synthetic correlation and p-value matrices using absolute correlation > 0.35, p < 0.001, signed adjacency, TOM and dynamic tree cutting. The separate `network_analysis/run_fastspar.sh` script records upstream correlation and bootstrap p-value estimation. The demonstration uses artificial matrices for the subsequent network analysis.

Code: [`network_analysis/`](network_analysis/).

### Microbiome variance explained by host factors

Estimate unadjusted single-covariate R-squared using Bray-Curtis PERMANOVA with 999 permutations, and perform forward RDA selection.

Code: [`microbiome_variance/`](microbiome_variance/).

### Microbial signatures of metabolic phenotypes

Use a 90/10 train/test partition for five binary tasks and nine continuous targets. Fit clustering, feature screening and categorical encoding on the training partition. Transform inputs with `2*x-1` and scale continuous targets to [0,1] using cohort minima and maxima. The shared MLP has widths 256 and 128, dropout 0.1, Adam learning rate 0.008 and 300 epochs. Compare Random Forest, XGBoost, CatBoost and TabNet for MetS classification. Core-module features are calculated from the supplied network module assignments, which the example derives from synthetic correlation matrices. Select the checkpoint by test-partition MetS AUROC. All task heads use sigmoid outputs.

Code: [`health_disease_prediction/`](health_disease_prediction/).

### Statistical mediation

Fit forward and reverse models with age, sex, ethnicity and province adjustment. Binary responses use binomial GLMs; continuous responses use linear models. Use 1,000 nonparametric bootstrap draws. Main-figure selection uses positive ACME, BH FDR < 0.05 and a larger absolute forward than reverse mediated proportion. Export forward and reverse mediation estimates.

Code: [`mediation_analysis/`](mediation_analysis/).

### Strain-level associations

Test internal-node membership in synthetic phylogenetic trees using binomial regression.

Code: [`strain_analysis/`](strain_analysis/).

### Synthetic external-cohort examples

Estimate cohort-specific odds ratios and ROC curves using independently generated synthetic cohorts.

Code: [`external_validation/`](external_validation/).

### Supporting R scripts

Shared readers, CLR transformation, cluster scores and plotting functions. All inputs are read from Mock_data relative to the project root.

Code: [`r_scripts_library/`](r_scripts_library/).

### Figure assembly

Assemble figures from synthetic analysis results.

Code: [`plots/`](plots/).

### Installation and code use instructions

Use R and Python in separate project environments. Reference Python package versions are listed in `requirements-tested.txt`. R dependencies are listed in `install_dependencies.R`.

```sh
Rscript install_dependencies.R
python -m pip install -r requirements.txt
Rscript run_all.R
python health_disease_prediction/train.py
python health_disease_prediction/benchmark.py
python health_disease_prediction/explain_stomatotype.py
```

Run commands from the repository root. `CNHS_R_LIBRARY` optionally selects an R package library; otherwise `Rlibrary/` is used. Analysis reads the supplied synthetic inputs without regenerating them. The full example includes slow DMM, rarefaction and bootstrap calculations. Use `Rscript run_all.R --skip-mediation` to run the other R modules separately.

The five outcomes are MetS, OB (obesity), HTN (hypertension), DLD (dyslipidaemia) and T2DM (type 2 diabetes mellitus). Continuous targets are FPG, TC, TG, HDL-C, LDL-C, SBP, DBP, height and weight. CNHS denotes China National Health Survey; CLR denotes centred log-ratio; CH denotes Calinski–Harabasz; ACME denotes average causal mediation effect; PM denotes proportion mediated.

### Supporting documentation

`docs/figure_code_map.md` lists the analysis entry points associated with the main figures, supplementary figures and supplementary tables. Each analysis directory contains a method overview and code-use instructions.

All supplied tables are generated synthetic examples. Run the scripts to create local analysis outputs; output directories are excluded by `.gitignore`.

### Synthetic input preparation

`Rscript prepare_mock_data.R` prepares inputs when no generated data files are present. `Rscript prepare_mock_data.R --overwrite` explicitly replaces synthetic input files. Preparation generates abundance tables, sampled outcome labels, external-cohort examples, taxonomy, random trees and network fixtures. `run_all.R` reads existing inputs and stops if required inputs are missing. Analysis modules write to `results/`, `plots/` and `logs/`.

### Repeated association inference

Each of 50 matched cohorts uses ordinary least squares and within-repeat BH adjustment. The median BH-adjusted p-value below 0.05 defines an exploratory stability screen. Formal screening uses `min(1, 2 * median(raw_p))` over all 50 scheduled repeats, followed by Benjamini–Yekutieli correction across all genus/species/pathway × disease combinations. Missing or non-estimable repeats contribute p=1. The formal threshold is 0.05. This tests the intersection null of no association in every scheduled matched analysis and assumes each component p-value is valid; it is not a test of a shared effect magnitude. Downstream feature selection uses the formal table.

### Prediction bundles

Training writes one directory per active feature set under `results/bundle_*`, containing `weights.pt` and `schema.json`. The schema records input and target transformations, cluster centers, category levels, feature dictionaries, task order and dependency versions. Required fields, genus proportions and category levels are checked during prediction.

```sh
python health_disease_prediction/predict.py --bundle results/bundle_stomatotype --genus Mock_data/genus_relative.csv --host Mock_data/metadata.csv --output results/inference
```

`--core-modules auto` uses an available core dictionary, `required` requires it, and `off` excludes it. `--feature-alpha` controls training-only genus screening. The active feature-set manifest defines the expected regression metric combinations.

### Two-stomatotype analysis and association heatmaps

The paper two-type mode uses k=2 for k-means and PAM and evaluates bootstrap stability at k=2. Candidate CH scores are descriptive diagnostics. Association heatmaps use symmetric color limits about zero; zero is the neutral color.

External core-feature ROC analysis: `python external_validation/random_forest_roc.py`. This separate Python entry uses stratified five-fold random forests; see `external_validation/README.md`.
