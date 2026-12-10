# Covariate matching

Select one control at random from the five nearest available controls, without replacement, over 50 seeds. 

## Code

- `matching.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

Categorical balance uses Fisher tests with Monte Carlo simulation for tables larger than 2 by 2 (default B=2000). Continuous variables use Wilcoxon rank-sum tests.
