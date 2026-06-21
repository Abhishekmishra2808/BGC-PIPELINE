#!/usr/bin/env python3
"""
Generate publication figures from ablation benchmark outputs.

Reads JSON from benchmarking/run_ablation.py and writes PNG/PDF to figures/.

Usage:
    python benchmarking/generate_paper_figures.py \
        --ablation-dir results/ablation \
        --mibig-dir data/mibig_gbk_4.0 \
        --output-dir results/ablation/figures
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

_ROOT = Path(__file__).resolve().parents[1]
_SCRIPTS = _ROOT / "scripts"
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
except ImportError:
    sys.exit("matplotlib required: pip install matplotlib")

try:
    from sklearn.metrics import RocCurveDisplay, confusion_matrix
    from sklearn.model_selection import train_test_split
    from sklearn.preprocessing import StandardScaler
    from sklearn.decomposition import PCA
    from sklearn.ensemble import RandomForestClassifier
except ImportError:
    sys.exit("scikit-learn required")

from vqc_ranking import (  # noqa: E402
    ALL_FEATURES,
    N_QUBITS,
    N_LAYERS,
    _parse_mibig,
    _build_vqc,
    _train_vqc,
    _evaluate_vqc,
    _normalise,
)


def _load_json(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(f"Missing {path} — run benchmarking/run_ablation.py first")
    return json.loads(path.read_text())


def plot_architecture_ablation(ablation: dict, out_dir: Path) -> Path:
    configs = [c for c in ablation.get("all_configs", []) if "roc_auc" in c]
    if not configs:
        raise ValueError("No valid architecture ablation results")

    labels = [f"{c['n_qubits']}q×{c['n_layers']}L" for c in configs]
    aucs = [c["roc_auc"] for c in configs]
    accs = [c["accuracy"] for c in configs]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(len(labels))
    w = 0.35
    ax.bar(x - w / 2, aucs, w, label="ROC-AUC", color="#4C72B0")
    ax.bar(x + w / 2, accs, w, label="Accuracy", color="#55A868")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Score")
    ax.set_title("VQC architecture ablation (MiBIG hold-out)")
    ax.legend(loc="lower right")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    path = out_dir / "fig_architecture_ablation.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def plot_confusion_matrices(classical: dict, cv: dict, out_dir: Path) -> list[Path]:
    paths: list[Path] = []
    models = classical.get("models", {})

    # Prefer VQC from CV, then top classical models
    plot_list: list[tuple[str, np.ndarray]] = []
    vqc_folds = cv.get("cv_summary", {}).get("VQC_PennyLane", {}).get("fold_detail", [])
    if vqc_folds:
        cms = [np.array(f["confusion_matrix"]) for f in vqc_folds]
        plot_list.append(("VQC (PennyLane)", np.mean(cms, axis=0)))

    for name in ["RandomForest", "XGBoost", "MLP", "LogisticRegression"]:
        if name in models:
            cm = np.array(models[name]["avg_confusion_matrix"])
            plot_list.append((name, cm))

    n = len(plot_list)
    if n == 0:
        return paths

    cols = min(3, n)
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4 * cols, 4 * rows))
    axes = np.atleast_1d(axes).flatten()
    cmap = LinearSegmentedColormap.from_list("bgc", ["#ffffff", "#4C72B0"])

    for i, (name, cm) in enumerate(plot_list):
        ax = axes[i]
        im = ax.imshow(cm, cmap=cmap, vmin=0)
        ax.set_title(name)
        ax.set_xlabel("Predicted")
        ax.set_ylabel("True")
        ax.set_xticks([0, 1])
        ax.set_yticks([0, 1])
        ax.set_xticklabels(["Inactive", "Active"])
        ax.set_yticklabels(["Inactive", "Active"])
        for r in range(2):
            for c in range(2):
                ax.text(c, r, f"{cm[r, c]:.0f}", ha="center", va="center", color="black")
        fig.colorbar(im, ax=ax, fraction=0.046)

    for j in range(i + 1, len(axes)):
        axes[j].axis("off")

    n_folds = cv.get("n_folds", 5)
    fig.suptitle(f"Average confusion matrices ({n_folds}-fold CV)", y=1.02)
    fig.tight_layout()
    path = out_dir / "fig_confusion_matrices.png"
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    paths.append(path)
    return paths


def plot_feature_importance(classical: dict, out_dir: Path) -> Path | None:
    imp = classical.get("feature_importance", {})
    if not imp:
        return None

    names = list(imp.keys())[:15]
    means = [imp[n]["mean"] for n in names]

    fig, ax = plt.subplots(figsize=(8, 5))
    y = np.arange(len(names))
    ax.barh(y, means, color="#4C72B0")
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel("Mean feature importance (Random Forest)")
    ax.set_title("Top biosynthetic features (20-feature vector)")
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    path = out_dir / "fig_feature_importance.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def plot_roc_curves(mibig_dir: Path, out_dir: Path, seed: int = 42) -> Path:
    """Hold-out ROC for VQC vs Random Forest on MiBIG (same split as ablation)."""
    X, y, _ = _parse_mibig(mibig_dir)
    X_tr, X_va, y_tr, y_va = train_test_split(
        X, y, test_size=0.15, random_state=seed, stratify=y)

    # Random Forest on raw 20 features
    scaler = StandardScaler()
    X_tr_s = scaler.fit_transform(X_tr)
    X_va_s = scaler.transform(X_va)
    rf = RandomForestClassifier(
        n_estimators=300, max_depth=12, class_weight="balanced",
        random_state=seed, n_jobs=-1,
    )
    rf.fit(X_tr_s, y_tr)
    rf_probs = rf.predict_proba(X_va_s)[:, 1]

    # VQC on PCA-reduced features
    qml_tr, qml_va = 250, 80
    if len(X_tr) > qml_tr:
        X_qtr, _, y_qtr, _ = train_test_split(
            X_tr, y_tr, train_size=qml_tr, random_state=seed, stratify=y_tr)
    else:
        X_qtr, y_qtr = X_tr, y_tr
    if len(X_va) > qml_va:
        X_qva, _, y_qva, _ = train_test_split(
            X_va, y_va, train_size=qml_va, random_state=seed, stratify=y_va)
    else:
        X_qva, y_qva = X_va, y_va

    sc_pca = StandardScaler()
    sc_pca.fit(X_tr)
    pca = PCA(n_components=N_QUBITS, random_state=seed)
    pca.fit(sc_pca.transform(X_tr))
    (X_tr_n, X_va_n), _, _ = _normalise(
        pca.transform(sc_pca.transform(X_qtr)),
        pca.transform(sc_pca.transform(X_qva)),
    )
    circuit, weights = _build_vqc()
    best_w, _, _ = _train_vqc(circuit, weights, X_tr_n, y_qtr, X_va_n, y_qva)
    vqc_m = _evaluate_vqc(circuit, best_w, X_va_n, y_qva)
    vqc_probs = np.array(vqc_m["probs"])

    fig, ax = plt.subplots(figsize=(6, 5))
    RocCurveDisplay.from_predictions(y_qva, vqc_probs, name="VQC (PennyLane)", ax=ax)
    RocCurveDisplay.from_predictions(y_va, rf_probs, name="Random Forest", ax=ax)
    ax.plot([0, 1], [0, 1], "k--", alpha=0.4)
    ax.set_title(f"ROC curves — MiBIG hold-out ({N_QUBITS}q×{N_LAYERS}L VQC)")
    ax.legend(loc="lower right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    path = out_dir / "fig_roc_curves.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def plot_cv_summary(cv: dict, out_dir: Path) -> Path:
    summary = cv.get("cv_summary", {})
    names, aucs, auc_err = [], [], []
    for name, data in summary.items():
        m = data.get("metrics", {}).get("roc_auc")
        if not m:
            continue
        names.append(name.replace("_", " "))
        aucs.append(m["mean"])
        auc_err.append(m["std"])

    order = np.argsort(aucs)[::-1]
    names = [names[i] for i in order]
    aucs = [aucs[i] for i in order]
    auc_err = [auc_err[i] for i in order]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(len(names))
    ax.bar(x, aucs, yerr=auc_err, capsize=4, color="#4C72B0", ecolor="#333333")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=25, ha="right")
    ax.set_ylim(0, 1.05)
    n_folds = cv.get("n_folds", 5)
    ax.set_ylabel(f"ROC-AUC ({n_folds}-fold CV)")
    ax.set_title("Model comparison on MiBIG 4.0")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    path = out_dir / "fig_cv_roc_auc.png"
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate paper figures from ablation outputs")
    parser.add_argument("--ablation-dir", default="results/ablation")
    parser.add_argument("--mibig-dir", default="data/mibig_gbk_4.0")
    parser.add_argument("--output-dir", default=None,
                        help="Default: <ablation-dir>/figures")
    parser.add_argument("--skip-roc", action="store_true",
                        help="Skip ROC re-training (faster; uses existing JSON only)")
    args = parser.parse_args()

    ablation_dir = Path(args.ablation_dir)
    out_dir = Path(args.output_dir or ablation_dir / "figures")
    out_dir.mkdir(parents=True, exist_ok=True)

    classical = _load_json(ablation_dir / "classical_comparison.json")
    cv = _load_json(ablation_dir / "cv_results.json")
    ablation_path = ablation_dir / "ablation_architecture.json"
    ablation = _load_json(ablation_path) if ablation_path.exists() else {}

    written: list[Path] = []
    written.append(plot_cv_summary(cv, out_dir))
    written.append(plot_architecture_ablation(ablation, out_dir))
    written.extend(plot_confusion_matrices(classical, cv, out_dir))
    fi = plot_feature_importance(classical, out_dir)
    if fi:
        written.append(fi)
    if not args.skip_roc:
        print("  [ROC] Re-training VQC + RF for hold-out ROC curve (~5–15 min) ...")
        written.append(plot_roc_curves(Path(args.mibig_dir), out_dir))

    print("\nGenerated figures:")
    for p in written:
        print(f"  {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
