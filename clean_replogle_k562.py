"""Create auditable analysis-ready views of Replogle K562 GWPS pseudobulk.

The authors' files are already processed at the cell level. This script applies
only a clearly recorded perturbation group size filter and removes genes with
nonfinite values in the authors' normalized matrix; it does not re-normalize.
"""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent / "data" / "replogle_k562"
RAW = ROOT / "K562_gwps_raw_bulk_01.h5ad"
NORMALIZED = ROOT / "K562_gwps_normalized_bulk_01.h5ad"
RAW_CLEAN = ROOT / "K562_gwps_qc25_raw.h5ad"
NORMALIZED_CLEAN = ROOT / "K562_gwps_qc25_normalized_finite.h5ad"
MIN_CELLS = 25
CHUNK_ROWS = 500


def row_metadata(source: ad.AnnData) -> pd.DataFrame:
    obs = source.obs.copy()
    parts = obs.index.to_series().str.split("_", n=1).str[-1].str.rsplit("_", n=2)
    if not parts.map(len).eq(3).all():
        raise ValueError("Unexpected perturbation label format")
    obs["target_symbol"] = parts.map(lambda x: x[0])
    obs["target_design"] = parts.map(lambda x: x[1])
    obs["target_gene_id"] = parts.map(lambda x: x[2]).replace(
        {"nan": "", "non-targeting": ""}
    )
    obs["has_target_gene_id"] = obs.target_gene_id.ne("")
    obs["is_nontargeting"] = obs.target_symbol.eq("non-targeting")
    obs["is_core_control"] = obs.core_control.astype(bool)
    obs["passes_qc25"] = obs.num_cells_filtered.ge(MIN_CELLS).fillna(False)
    obs["target_knockdown_ge30pct_or_unmeasured"] = (
        obs.fold_expr.le(0.7) | obs.fold_expr.isna()
    ) & ~obs.is_nontargeting
    obs["paper_strong_approx"] = (
        obs.passes_qc25
        & obs.target_knockdown_ge30pct_or_unmeasured
        & obs.anderson_darling_counts.ge(50)
    )
    return obs


def nonfinite_genes(source: ad.AnnData, row_keep: np.ndarray) -> tuple[np.ndarray, int]:
    bad = np.zeros(source.n_vars, dtype=bool)
    nonfinite_entries = 0
    for start in range(0, source.n_obs, CHUNK_ROWS):
        block = np.asarray(source.X[start : start + CHUNK_ROWS, :])
        block = block[row_keep[start : start + len(block)]]
        if len(block):
            finite = np.isfinite(block)
            bad |= ~finite.all(axis=0)
            nonfinite_entries += int((~finite).sum())
    return bad, nonfinite_entries


def write_subset(
    source_path: Path,
    destination: Path,
    row_keep: np.ndarray,
    gene_keep: np.ndarray,
    obs: pd.DataFrame,
    description: str,
) -> None:
    source = ad.read_h5ad(source_path, backed="r")
    try:
        matrix = np.empty((int(row_keep.sum()), int(gene_keep.sum())), dtype=np.float32)
        destination_row = 0
        for start in range(0, source.n_obs, CHUNK_ROWS):
            block = np.asarray(source.X[start : start + CHUNK_ROWS, :])
            selected = block[row_keep[start : start + len(block)]][:, gene_keep]
            matrix[destination_row : destination_row + len(selected), :] = selected
            destination_row += len(selected)
        if destination_row != len(matrix):
            raise RuntimeError("Row count changed while copying matrix")
        clean = ad.AnnData(
            X=matrix,
            obs=obs.loc[source.obs_names[row_keep]].copy(),
            var=source.var.loc[source.var_names[gene_keep]].copy(),
        )
    finally:
        source.file.close()
    clean.uns["provenance"] = {
        "source_file": source_path.name,
        "source_article_doi": "10.25452/figshare.plus.20029387.v1",
        "row_filter": "num_cells_filtered >= 25",
        "gene_filter": description,
        "authors_normalization_preserved": True,
        "cleaning_script": "clean_replogle_k562.py",
    }
    temp = destination.with_suffix(".part.h5ad")
    clean.write_h5ad(temp, compression="gzip")
    temp.replace(destination)
    print(f"Wrote {destination.name}: {clean.n_obs} rows x {clean.n_vars} genes", flush=True)
    del clean


def main() -> None:
    raw = ad.read_h5ad(RAW, backed="r")
    norm = ad.read_h5ad(NORMALIZED, backed="r")
    try:
        if raw.shape != norm.shape or not raw.obs_names.equals(norm.obs_names) or not raw.var_names.equals(norm.var_names):
            raise ValueError("Raw and normalized axes do not match")
        obs = row_metadata(raw)
        row_keep = obs.passes_qc25.to_numpy(dtype=bool)
        bad_genes, nonfinite_entries = nonfinite_genes(norm, row_keep)
        genes = raw.var.copy()
        genes["has_nonfinite_normalized_value_after_qc25"] = bad_genes
        genes["included_in_normalized_clean"] = ~bad_genes
        obs.to_csv(ROOT / "perturbation_qc.tsv", sep="\t", index_label="gene_transcript")
        genes.to_csv(ROOT / "gene_qc.tsv", sep="\t", index_label="gene_id")
        summary = {
            "source_article_doi": "10.25452/figshare.plus.20029387.v1",
            "paper_methods": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/",
            "input_rows": int(raw.n_obs),
            "input_genes": int(raw.n_vars),
            "min_filtered_cells": MIN_CELLS,
            "retained_rows": int(row_keep.sum()),
            "excluded_rows": int((~row_keep).sum()),
            "excluded_rows_missing_filtered_cell_count": int(obs.num_cells_filtered.isna().sum()),
            "excluded_rows_fewer_than_25_filtered_cells": int(obs.num_cells_filtered.lt(MIN_CELLS).sum()),
            "retained_core_controls": int((obs.is_core_control & obs.passes_qc25).sum()),
            "approx_paper_strong_rows": int(obs.paper_strong_approx.sum()),
            "nonfinite_normalized_entries_in_retained_rows": nonfinite_entries,
            "genes_with_nonfinite_normalized_values": int(bad_genes.sum()),
            "retained_normalized_genes": int((~bad_genes).sum()),
            "note": "The approximate strong subset may differ from the paper's reported 1,973 due to unreleased or differently computed intermediate statistics.",
        }
    finally:
        raw.file.close()
        norm.file.close()

    write_subset(
        RAW,
        RAW_CLEAN,
        row_keep,
        np.ones(len(genes), dtype=bool),
        obs,
        "all 8248 released genes; all raw values finite",
    )
    write_subset(
        NORMALIZED,
        NORMALIZED_CLEAN,
        row_keep,
        ~bad_genes,
        obs,
        "exclude any gene with nonfinite z-score in a retained row",
    )
    (ROOT / "cleaning_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
