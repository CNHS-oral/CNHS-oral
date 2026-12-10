# Microbial signatures of metabolic phenotypes

Use a 90/10 train/test partition for five binary tasks and nine continuous targets. Fit clustering, feature screening and categorical encoding on the training partition. Transform inputs with `2*x-1` and scale continuous targets to [0,1] using cohort minima and maxima. The shared MLP has widths 256 and 128, dropout 0.1, Adam learning rate 0.008 and 300 epochs. Compare Random Forest, XGBoost, CatBoost and TabNet. Core-module features use a predefined synthetic fixture. Select the checkpoint by test-partition MetS AUROC. All task heads use sigmoid outputs.

## Code

- `benchmark.py`
- `explain_stomatotype.py`
- `model.py`
- `train.py`

## Code use

Run from the repository root. Inputs, outputs and dependencies are listed in `docs/input_output.md`.

## Model inference

`train.py` writes complete model bundles and an active feature-set manifest. `predict.py --bundle <directory> --genus <csv> --host <csv> --output <directory>` applies the saved transformations and network. Missing fields, missing genera, duplicate identifiers, nonfinite predictors and unseen categories raise errors. Inputs use the recorded units and genus proportions summing to one. Output columns follow saved task order.

The learning rate is multiplied by 0.1 after epochs E//2, E*3//4 and E*7//8 using MultiStepLR, where E is the total number of epochs.

At each epoch, retain all MetS cases and sample an equal-sized cyclic block of controls, then shuffle batches of 1024 samples. Classification and regression use separate AutomaticWeightedLoss objects; Adam updates network parameters. Regression uses SmoothL1 loss and classification uses binary cross-entropy. Model bundles use schema version 2 with target minima and ranges for inverse transformation.

TabNet uses a step scheduler (step_size=10, gamma=0.8), an AUC evaluation set, balanced sample weights, batch_size=128 and virtual_batch_size=32; remaining fit settings use package defaults.

Stomatotype SHAP analysis reads existing `results/stomatotypes.csv` labels and CLR-transformed genus profiles (pseudocount 1e-9). Five stratified folds use shuffle=True and seed 42. Each fold trains a 500-tree entropy random forest with seed 13 and explains its test samples with TreeExplainer. Outputs preserve sample identifiers and explain the Prevotella–Veillonella class.
