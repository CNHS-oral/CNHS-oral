from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve
import shap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--labels", type=Path, default=root / "results/stomatotypes.csv")
    parser.add_argument("--output-dir", type=Path, default=root)
    args = parser.parse_args()
    results = args.output_dir / "results"
    plots = args.output_dir / "plots"
    results.mkdir(parents=True, exist_ok=True)
    plots.mkdir(parents=True, exist_ok=True)
    x = pd.read_csv(root / "Mock_data/genus_relative.csv", index_col=0)
    labels = pd.read_csv(args.labels, index_col=0)
    if x.index.has_duplicates or labels.index.has_duplicates or x.columns.has_duplicates:
        raise ValueError("Duplicate sample or feature identifiers")
    if not set(x.index).issubset(labels.index):
        raise ValueError("Missing stomatotype labels")
    group = labels.loc[x.index, "stomatotype"]
    keep = group.notna()
    x, group = x.loc[keep], group.loc[keep]
    if set(group) != {"Neisseria", "Prevotella_Veillonella"}:
        raise ValueError("Two named stomatotypes are required")
    y = (group == "Prevotella_Veillonella").to_numpy(dtype=int)
    if min(np.bincount(y)) < 5:
        raise ValueError("Each stomatotype needs at least five samples")
    values = x.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values.sum(1) <= 0).any():
        raise ValueError("Invalid abundance profiles")
    # Apply CLR with a fixed pseudocount to each sample.
    values = np.log(values + 1e-9)
    values -= values.mean(axis=1, keepdims=True)
    probability = np.full(len(x), np.nan)
    base_values = np.full(len(x), np.nan)
    folds = np.zeros(len(x), dtype=int)
    contributions = np.full(values.shape, np.nan)
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for fold, (train, test) in enumerate(cv.split(values, y), 1):
        model = RandomForestClassifier(n_estimators=500, criterion="entropy", random_state=13, n_jobs=2)
        model.fit(values[train], y[train])
        positive = list(model.classes_).index(1)
        probability[test] = model.predict_proba(values[test])[:, positive]
        explainer = shap.TreeExplainer(model)
        sv = explainer.shap_values(values[test])
        if isinstance(sv, list):
            sv = sv[positive]
        elif np.ndim(sv) == 3:
            sv = sv[:, :, positive]
        contributions[test] = sv
        base_values[test] = np.asarray(explainer.expected_value).reshape(-1)[positive]
        folds[test] = fold
    if not np.allclose(base_values + contributions.sum(1), probability, atol=1e-5):
        raise ValueError("SHAP contributions do not reconstruct class probabilities")
    pd.DataFrame(contributions, index=x.index, columns=x.columns).to_csv(results / "all_shap_values.csv")
    pd.DataFrame({"sample_id": x.index, "stomatotype": group, "outcome": y, "fold": folds,
                  "probability": probability, "base_value": base_values}).to_csv(results / "FigureS5_out_of_fold.csv", index=False)
    importance = np.abs(contributions).mean(axis=0)
    pd.DataFrame({"genus": x.columns, "mean_absolute_SHAP": importance}).to_csv(results / "FigureS5_SHAP.csv", index=False)
    auc = roc_auc_score(y, probability)
    settings = dict(AUROC=auc, samples=len(x), folds=5, cv_seed=42, trees=500,
                    criterion="entropy", forest_seed=13, pseudocount=1e-9,
                    positive_class="Prevotella_Veillonella", target="existing_stomatotype")
    (results / "FigureS5_settings.json").write_text(json.dumps(settings, indent=2))
    fpr, tpr, _ = roc_curve(y, probability)
    plt.figure()
    plt.plot(fpr, tpr, label=f"AUROC {auc:.3f}")
    plt.plot([0, 1], [0, 1], "k--")
    plt.legend()
    plt.title("Stomatotype classification (synthetic data)")
    plt.xlabel("False positive rate")
    plt.ylabel("True positive rate")
    plt.savefig(plots / "FigureS5_classifier_ROC.pdf")
    plt.close()
    order = np.argsort(importance)
    plt.figure(figsize=(8, 6))
    plt.barh(x.columns[order], importance[order])
    plt.xlabel("Mean absolute SHAP")
    plt.title("Stomatotype classifier contributions (synthetic data)")
    plt.tight_layout()
    plt.savefig(plots / "FigureS5_SHAP.pdf")
    plt.close()
    shap.summary_plot(contributions, values, feature_names=x.columns.tolist(), show=False)
    plt.title("Stomatotype classifier SHAP (synthetic data)")
    plt.tight_layout()
    plt.savefig(plots / "FigureS5_SHAP_summary.pdf")
    plt.close()


if __name__ == "__main__":
    main()
