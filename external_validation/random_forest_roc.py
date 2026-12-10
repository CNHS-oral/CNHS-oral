from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, roc_curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    output = args.output_dir or root / "results/external_roc"
    output.mkdir(parents=True, exist_ok=True)
    studies = pd.read_csv(root / "Mock_data/external_roc_studies.csv")
    summary, predictions, selections = [], [], []
    fig, ax = plt.subplots(figsize=(8, 6))
    for row in studies.itertuples(index=False):
        level = row.level
        if level not in ("genus", "species"):
            raise ValueError("Unknown feature level")
        dictionary = "external_core_genera.csv" if level == "genus" else "external_core_species.csv"
        core = pd.read_csv(root / "Mock_data" / dictionary)
        if not set(core.module) == {"C1A", "C1B"} or core.feature.duplicated().any():
            raise ValueError("A unique C1A/C1B feature dictionary is required")
        x = pd.read_csv(root / f"Mock_data/external_roc/{row.study}_abundance.csv", index_col=0)
        meta = pd.read_csv(root / f"Mock_data/external_roc/{row.study}_metadata.csv", index_col=0)
        if x.index.has_duplicates or meta.index.has_duplicates or x.columns.has_duplicates or set(x.index) != set(meta.index):
            raise ValueError("Duplicate or mismatched sample identifiers")
        y = meta.loc[x.index, "outcome"].to_numpy()
        if set(y) != {0, 1} or min(np.bincount(y.astype(int))) < 5:
            raise ValueError("Each class needs at least five samples")
        values = x.to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values < 0).any() or (values.sum(axis=1) <= 0).any():
            raise ValueError("Invalid abundance values")
        selected = core.loc[core.feature.isin(x.columns)]
        if set(selected.module) != {"C1A", "C1B"}:
            raise ValueError("Both core modules need available features")
        # Transform each complete profile before selecting core features.
        clr = np.log(values + 1e-9)
        clr -= clr.mean(axis=1, keepdims=True)
        features = clr[:, x.columns.get_indexer(selected.feature)]
        probability = np.full(len(y), np.nan)
        folds = np.zeros(len(y), dtype=int)
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        for fold, (train, test) in enumerate(cv.split(features, y), 1):
            model = RandomForestClassifier(n_estimators=500, criterion="entropy", random_state=13, n_jobs=2)
            model.fit(features[train], y[train])
            probability[test] = model.predict_proba(features[test])[:, list(model.classes_).index(1)]
            folds[test] = fold
        score = roc_auc_score(y, probability)
        fpr, tpr, thresholds = roc_curve(y, probability)
        pd.DataFrame({"fpr": fpr, "tpr": tpr, "threshold": thresholds}).to_csv(output / f"{row.study}_curve.csv", index=False)
        predictions.append(pd.DataFrame({"study": row.study, "sample_id": x.index, "outcome": y, "fold": folds, "probability": probability}))
        summary.append(dict(study=row.study, disease=row.disease, level=level, n=len(y), cases=int(y.sum()), features=len(selected), AUROC=score))
        for item in core.itertuples(index=False):
            selections.append(dict(study=row.study, feature=item.feature, module=item.module, available=item.feature in x.columns))
        ax.plot(fpr, tpr, label=f"{row.disease} ({level}), AUC={score:.2f}")
    pd.DataFrame(summary).to_csv(output / "AUROC.csv", index=False)
    pd.concat(predictions).to_csv(output / "out_of_fold_predictions.csv", index=False)
    pd.DataFrame(selections).to_csv(output / "feature_dictionary.csv", index=False)
    (output / "settings.json").write_text(json.dumps(dict(model="RandomForestClassifier", n_estimators=500, criterion="entropy", random_state=13, folds=5, cv_random_state=42, pseudocount=1e-9), indent=2))
    ax.plot([0, 1], [0, 1], "k--")
    ax.set(xlabel="1 - Specificity", ylabel="Sensitivity", title="Core microbiota prediction (synthetic data)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(output / "ROC.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
