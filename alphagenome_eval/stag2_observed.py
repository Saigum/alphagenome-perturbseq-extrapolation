"""Prepare observed K562 STAG2 R614* bulk RNA-seq effects for model comparison.

Input: GEO GSE131448 count matrix and GRCh38 GENCODE v24 gene annotation.
CPM is for visualization and effect ranking, not a differential-expression test.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


VARIANT_CHROM = "chrX"
VARIANT_POS_1BASED = 124063866
WINDOW_SIZE = 1 << 20
ATTR = re.compile(r'([\w]+) "([^"]*)"')


def annotations(path: Path) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = dict(ATTR.findall(fields[8]))
            rows.append((attrs["gene_id"].split(".")[0], attrs.get("gene_name", ""),
                         attrs.get("gene_type", ""), fields[0], int(fields[3]) - 1, int(fields[4])))
    return pd.DataFrame(rows, columns=["gene_id", "symbol", "gene_type", "chrom", "start", "end"])


def prepare(counts_path: Path, gtf_path: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_path, sep="\t").rename(columns={"ENSEMBL ID": "gene_id"})
    counts["gene_id"] = counts["gene_id"].str.split(".").str[0]
    sample_cols = list(counts.columns[1:])
    if len(sample_cols) != 15 or counts["gene_id"].duplicated().any():
        raise ValueError("Unexpected count matrix shape or duplicate gene identifiers")
    values = counts[sample_cols].to_numpy(dtype=np.float64)
    if (values < 0).any() or not np.allclose(values, np.rint(values)):
        raise ValueError("Expected nonnegative integer read counts")
    library_sizes = values.sum(axis=0)
    cpm = values / library_sizes * 1_000_000
    sample_to_col = {sample: i for i, sample in enumerate(sample_cols)}
    groups = {
        "wt": [f"K562WT_Rep{i}" for i in range(1, 4)],
        "heterozygous_1": [f"STAG2heterozygous1_Rep{i}" for i in range(1, 4)],
        "heterozygous_2": [f"STAG2heterozygous2_Rep{i}" for i in range(1, 4)],
        "null_A": [f"STAG2homozygous1_Rep{i}" for i in range(1, 4)],
        "null_B": [f"STAG2homozygous2_Rep{i}" for i in range(1, 4)],
    }
    means = {name: cpm[:, [sample_to_col[s] for s in samples]].mean(axis=1)
             for name, samples in groups.items()}
    out = counts[["gene_id"]].copy()
    for name, mean in means.items():
        out[f"{name}_mean_cpm"] = mean
    for name in ("heterozygous_1", "heterozygous_2", "null_A", "null_B"):
        out[f"{name}_log2fc_vs_wt"] = np.log2((means[name] + 0.5) / (means["wt"] + 0.5))

    pos0 = VARIANT_POS_1BASED - 1
    window_start = pos0 - WINDOW_SIZE // 2
    window_end = window_start + WINDOW_SIZE
    out = out.merge(annotations(gtf_path), on="gene_id", how="left", validate="one_to_one")
    out["in_variant_window"] = ((out["chrom"] == VARIANT_CHROM)
                                & (out["start"] >= window_start)
                                & (out["end"] <= window_end))
    out.to_csv(output_dir / "observed_expression.tsv", sep="\t", index=False, float_format="%.6g")

    stag2 = out.loc[out["gene_id"] == "ENSG00000101972"].iloc[0]
    expressed = means["wt"] >= 1
    null_a = out["null_A_log2fc_vs_wt"].to_numpy()
    null_b = out["null_B_log2fc_vs_wt"].to_numpy()
    summary = {
        "source": "GEO GSE131448",
        "variant": "GRCh38 chrX:124063866 C>T; STAG2 c.1840C>T, p.R614*",
        "model_edit": "stop SNV only; published clone also contains an unspecified silent PAM edit",
        "normalization": "sample read counts / sample library size * 1e6 (CPM)",
        "log2fc_pseudocount_cpm": 0.5,
        "samples": {name: samples for name, samples in groups.items()},
        "n_genes": int(len(out)),
        "n_genes_expressed_wt_cpm_ge_1": int(expressed.sum()),
        "variant_window_grch38_0based_halfopen": [VARIANT_CHROM, window_start, window_end],
        "n_measured_genes_entirely_in_window": int(out["in_variant_window"].sum()),
        "n_wt_expressed_genes_entirely_in_window": int((out["in_variant_window"] & expressed).sum()),
        "stag2_mean_cpm": {name: round(float(stag2[f"{name}_mean_cpm"]), 3) for name in groups},
        "stag2_null_log2fc": {name: round(float(stag2[f"{name}_log2fc_vs_wt"]), 3)
                              for name in ("null_A", "null_B")},
        "null_A_vs_null_B_pearson_expressed": round(float(np.corrcoef(null_a[expressed], null_b[expressed])[0, 1]), 3),
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", type=Path, default=Path("data/stag2_k562/GSE131448_RNASeq_allcounts_K562WT_STAG2mutants.txt.gz"))
    parser.add_argument("--gtf", type=Path, default=Path("data/source/ENCFF824ZKD.gtf.gz"))
    parser.add_argument("--output", type=Path, default=Path("runs/stag2_k562"))
    args = parser.parse_args()
    prepare(args.counts, args.gtf, args.output)


if __name__ == "__main__":
    main()
