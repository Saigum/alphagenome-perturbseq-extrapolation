"""Compare local predicted variant effects with observed CRISPRi effects."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def metrics(frame: pd.DataFrame) -> dict:
    x = frame.predicted_log2fc.to_numpy()
    y = frame.observed_log2fc.to_numpy()
    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    result = {"n_gene_perturbation_pairs": int(len(x)),
              "n_perturbations": int(frame.loc[valid, "job_id"].nunique())}
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        result.update(pearson=None, spearman=None)
    else:
        result.update(pearson=float(pearsonr(x, y).statistic),
                      spearman=float(spearmanr(x, y).statistic))
    # Resample perturbation groups, since genes from one group are dependent.
    if result["n_perturbations"] >= 10 and result["pearson"] is not None:
        ids = frame.loc[valid, "job_id"].to_numpy()
        groups = [np.flatnonzero(ids == job) for job in np.unique(ids)]
        rng = np.random.default_rng(17)
        draws = {"pearson": [], "spearman": []}
        for _ in range(300):
            sample = np.concatenate([groups[i] for i in rng.integers(len(groups), size=len(groups))])
            if np.std(x[sample]) == 0 or np.std(y[sample]) == 0:
                continue
            draws["pearson"].append(float(np.corrcoef(x[sample], y[sample])[0, 1]))
            draws["spearman"].append(float(spearmanr(x[sample], y[sample]).statistic))
        for name, values in draws.items():
            result[name + "_95pct_cluster_bootstrap_ci"] = (
                [float(q) for q in np.quantile(values, [0.025, 0.975])] if values else None)
    result["mean_absolute_error_log2fc"] = float(np.mean(np.abs(x-y))) if len(x) else None
    result["zero_effect_baseline_mae_log2fc"] = float(np.mean(np.abs(y))) if len(x) else None
    changed = np.abs(y) >= 0.25
    result["direction_accuracy_observed_abs_log2fc_ge_0_25"] = (
        float(np.mean(np.sign(x[changed]) == np.sign(y[changed]))) if changed.any() else None)
    result["n_observed_abs_log2fc_ge_0_25"] = int(changed.sum())
    result["n_predicted_abs_log2fc_ge_0_25"] = int((np.abs(x) >= 0.25).sum())
    result["median_abs_predicted_log2fc"] = float(np.median(np.abs(x))) if len(x) else None
    result["median_abs_observed_log2fc"] = float(np.median(np.abs(y))) if len(x) else None
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default="runs/alphagenome/predictions.tsv", type=Path)
    parser.add_argument("--output-dir", default="runs/alphagenome", type=Path)
    parser.add_argument("--observed-pseudocount-cpm", type=float, default=1.0)
    parser.add_argument("--predicted-pseudocount-signal", type=float, default=1e-3)
    args = parser.parse_args()
    frame = pd.read_csv(args.input, sep="\t")
    for col in ("observed_cpm", "control_cpm", "reference_exon_mean", "alternate_exon_mean"):
        if (frame[col] < 0).any():
            raise ValueError(f"Negative {col}")
    frame["is_target"] = frame.is_target.astype(str).str.lower().eq("true")
    frame["observed_log2fc"] = np.log2(
        (frame.observed_cpm + args.observed_pseudocount_cpm) /
        (frame.control_cpm + args.observed_pseudocount_cpm))
    frame["predicted_log2fc"] = np.log2(
        (frame.alternate_exon_mean + args.predicted_pseudocount_signal) /
        (frame.reference_exon_mean + args.predicted_pseudocount_signal))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output_dir / "comparison.tsv", sep="\t", index=False)
    report = {
        "comparison": "Exploratory coding deletion prediction versus CRISPRi perturbation pseudobulk; not a knockout accuracy estimate",
        "model": "google/alphagenome-fold-0", "cell_line": "K562",
        "predicted_track": "EFO:0002067 polyA plus RNA-seq",
        "observed_unit": "library-size-normalized pseudobulk UMI CPM",
        "predicted_unit": "mean 1-bp AlphaGenome signal over union of exons",
        "observed_pseudocount_cpm": args.observed_pseudocount_cpm,
        "predicted_pseudocount_signal": args.predicted_pseudocount_signal,
        "target": metrics(frame[frame.is_target]),
        "non_target_local": metrics(frame[~frame.is_target]),
    }
    (args.output_dir / "metrics.json").write_text(json.dumps(report, indent=2) + "\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    for ax, (label, subset) in zip(axes, [("Target", frame[frame.is_target]),
                                          ("Other local genes", frame[~frame.is_target])]):
        ax.scatter(subset.observed_log2fc, subset.predicted_log2fc,
                   s=7, alpha=0.35, rasterized=True)
        ax.axhline(0, color="0.6", lw=0.7)
        ax.axvline(0, color="0.6", lw=0.7)
        ax.set_title(f"{label} (n={len(subset)})")
        ax.set_xlabel("Observed CRISPRi log2 fold change")
        ax.set_ylabel("Predicted deletion log2 fold change")
    fig.savefig(args.output_dir / "effect_scatter.png", dpi=160)
    plt.close(fig)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
