# Microbiome clustering

Compare k-means, PAM and DMM, evaluate CH scores and bootstrap stability, and display UMAP and Bray-Curtis PCoA. Descriptive clustering uses the example cohort; predictive clustering is fitted separately on training samples.

## Code

- `dmm.R`
- `stomatotypes.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

## Paper two-type mode

K-means and PAM use two clusters. Candidate CH curves describe other partitions; two-cluster bootstrap stability is evaluated separately. The named stomatotypes require Neisseria abundance. DMM model-selection outputs are descriptive comparisons.

DMM uses the two-component fit. Candidate CH scores use `clusterSim::index.G1` with Euclidean dissimilarity and medoid centres.
