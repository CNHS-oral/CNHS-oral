# Statistical mediation

Fit forward and reverse models with age, sex, ethnicity and province adjustment. Binary responses use binomial GLMs; continuous responses use linear models. Use 1,000 nonparametric bootstrap draws. Main-figure selection uses positive ACME, BH FDR < 0.05 and a larger absolute forward than reverse mediated proportion. Export forward and reverse mediation estimates.

## Code

- `mediation.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

## Figure S24

Select using unadjusted ACME p < 0.10. Both estimands and their p-values are exported. Only the five original disease outcomes are included.
