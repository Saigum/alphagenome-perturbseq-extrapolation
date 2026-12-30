"""Create a fully local, reproducible AlphaGenome job manifest."""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

import anndata as ad
import numpy as np

from . import WINDOW
from .annotations import choose_coding_deletion, load_genes


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", default="data/replogle_k562/K562_gwps_qc25_raw.h5ad")
    parser.add_argument("--gtf", default="data/source/ENCFF824ZKD.gtf.gz")
    parser.add_argument("--output", default="runs/alphagenome/jobs.jsonl")
    parser.add_argument("--limit", type=int, default=None, help="Pilot size; omitted means all eligible strong perturbations")
    parser.add_argument("--seed", type=int, default=17)
    args = parser.parse_args()

    data = ad.read_h5ad(args.h5ad, backed="r")
    obs = data.obs
    var_ids = list(data.var_names)
    gene_index = {gene_id: i for i, gene_id in enumerate(var_ids)}
    target_ids = set(obs.loc[obs.paper_strong_approx.astype(bool), "target_gene_id"].dropna())
    target_ids.discard("")
    genes = load_genes(args.gtf, set(var_ids) | target_ids)
    eligible = []
    for i, (_, row) in enumerate(obs.iterrows()):
        target = row.target_gene_id
        if bool(row.paper_strong_approx) and target in genes and target in gene_index:
            eligible.append(i)
    rng = random.Random(args.seed)
    rng.shuffle(eligible)
    if args.limit is not None:
        eligible = eligible[:args.limit]

    control_rows = np.flatnonzero(obs.is_core_control.astype(bool).to_numpy())
    if not len(control_rows):
        raise RuntimeError("No core controls found")
    control_cells = obs.iloc[control_rows].num_cells_filtered.to_numpy(dtype=float)
    control_matrix = np.asarray(data.X[control_rows, :], dtype=float)
    control_mean = np.average(control_matrix, axis=0, weights=control_cells)
    control_cpm = control_mean / control_mean.sum() * 1e6

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with output.open("w") as handle:
        for index in eligible:
            row = obs.iloc[index]
            target = genes[row.target_gene_id]
            if target.chrom not in {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}:
                continue
            choice = choose_coding_deletion(target, rng)
            if choice is None:
                continue
            position, transcript = choice
            window_start = position - WINDOW // 2
            if window_start < 0:
                continue
            window_end = window_start + WINDOW
            if target.start < window_start or target.end > window_end:
                continue
            group_mean = np.asarray(data.X[index, :], dtype=float).ravel()
            if group_mean.sum() <= 0:
                continue
            group_cpm = group_mean / group_mean.sum() * 1e6
            local = []
            for gene_id, gene in genes.items():
                if (gene.chrom != target.chrom or gene.start < window_start or
                        gene.end > window_end or not gene.exons or gene_id not in gene_index):
                    continue
                col = gene_index[gene_id]
                local.append({"gene_id": gene_id, "symbol": gene.symbol, "strand": gene.strand,
                              "exons": gene.exons, "observed_cpm": float(group_cpm[col]),
                              "control_cpm": float(control_cpm[col]),
                              "is_target": gene_id == target.gene_id})
            if not local:
                continue
            job = {"job_id": str(obs.index[index]), "chrom": target.chrom,
                   "window_start": window_start, "window_end": window_end,
                   "deletion_position_0based": position, "coding_transcript": transcript,
                   "target_gene_id": target.gene_id, "target_symbol": target.symbol,
                   "num_cells_filtered": int(row.num_cells_filtered), "genes": local,
                   "gtf_source": Path(args.gtf).name,
                   "observation_source": Path(args.h5ad).name}
            handle.write(json.dumps(job, separators=(",", ":")) + "\n")
            written += 1
    print(f"Wrote {written} jobs to {output}; selected {len(eligible)} eligible rows")


if __name__ == "__main__":
    main()
