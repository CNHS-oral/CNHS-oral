# Strain-level associations

Test internal-node membership in synthetic phylogenetic trees using binomial regression.

## Code

- `strain_models.R`
- `strain_pathways.R`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

## Node annotations and pathway panels

`strain_panels.R` reads the fitted node associations and marks positive and negative significant nodes on each synthetic tree. It exports observed case/control counts within selected nodes. For the two S23 example species, each selected node–pathway pair receives a clade abundance boxplot, a MetS/control composition pie and a highlighted tree. Pies count samples within the clade, not independently significant strains. Pathway comparisons retain the existing node selection and testing rules.
