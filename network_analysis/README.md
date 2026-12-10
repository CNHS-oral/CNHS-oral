# Core microbial modules

Analyse synthetic correlation and p-value matrices using absolute correlation > 0.35, p < 0.001, signed adjacency, TOM and dynamic tree cutting.

Correlation signs are mapped to adjacency weights with `(1 + sign(r)) / 2`: negative, zero and positive values become 0, 0.5 and 1. TOM dissimilarity is clustered using average linkage and dynamic tree cutting.

## Code

- `generate_network_fixture.R`
- `modules.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

Dynamic tree cutting uses `method="tree"` and `deepSplit=2`; minimum cluster size uses the package default.


## FastSpar upstream workflow

`run_fastspar.sh` records the upstream correlation workflow used before network construction. For each subgroup, FastSpar estimates the correlation and covariance matrices, generates 1,000 bootstrap tables, estimates bootstrap correlations with `-i 5`, and computes p-values with 1,000 permutations. The primary correlation command uses FastSpar defaults. Run each taxonomic level and subgroup separately.

Use Bash with FastSpar (`fastspar`, `fastspar_bootstrap`, `fastspar_pvalues`) and GNU Parallel installed, for example in Linux or WSL. Supply a FastSpar-format TSV with taxa in rows, samples in columns and `#OTU ID` as the first header field. The input must be prepared before invoking this script.

```sh
bash network_analysis/run_fastspar.sh /path/to/subgroup_counts.tsv results/fastspar/genus_LC1
```

The output directory must not already exist. It contains `median_correlation.tsv`, `median_covariance.tsv`, `pvalues.tsv`, `bootstrap_counts/` and `bootstrap_correlation/`. The `fake_data` prefix identifies bootstrap tables. Input files are read-only.

The supplied demonstration uses artificial matrices from `generate_network_fixture.R` for subsequent network analysis. `modules.R` reads these matrices from `Mock_data/network_fixture/`; it does not run FastSpar or automatically read `results/fastspar/`. `run_all.R` also leaves the FastSpar step separate. Figure S9 depicts the normal workflow beginning with FastSpar, while the example supplies simulated matrices at that stage.

## Module comparisons

`module_comparisons.R` sums abundances of features assigned to each nonzero module, compares stomatotypes and lifestyle groups using two-sided Wilcoxon rank-sum tests, and exports raw p-values. Lifestyle comparisons use samples retained by lifestyle clustering. Module 0 represents unassigned features and is excluded from core-module comparisons. Consensus graphs retain positive and negative edges. Degree and betweenness panels use the saved subgroup metrics. A membership table records core genera shared between amplicon and shotgun networks.
