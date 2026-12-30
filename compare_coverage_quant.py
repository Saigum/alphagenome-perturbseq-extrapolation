"""Compare exon-integrated BigWig signal with matched ENCODE gene quantification.

The comparison is restricted to GENCODE V24 protein-coding genes on chr12.
Run with a Python environment containing pandas and pyBigWig after download_data.py.
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pyBigWig


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "data" / "source"
GTF = SOURCE / "ENCFF824ZKD.gtf.gz"
QUANT = SOURCE / "ENCFF201HGA.tsv"
PLUS = SOURCE / "ENCFF710RYW.bigWig"
MINUS = SOURCE / "ENCFF886IDW.bigWig"
OUT = ROOT / "data" / "coverage_vs_gene_quant_chr12.tsv"
ATTR = re.compile(r'(\w+) "([^"]+)"')


def read_genes_and_exons():
    genes = {}
    exons = defaultdict(list)
    with gzip.open(GTF, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] != "chr12" or fields[2] not in ("gene", "exon"):
                continue
            attributes = dict(ATTR.findall(fields[8]))
            if attributes.get("gene_type") != "protein_coding":
                continue
            gene_id = attributes["gene_id"]
            if fields[2] == "gene":
                genes[gene_id] = {
                    "gene_name": attributes.get("gene_name", gene_id),
                    "strand": fields[6],
                }
            else:
                # GTF is 1-based inclusive; BigWig intervals are 0-based half-open.
                exons[gene_id].append((int(fields[3]) - 1, int(fields[4])))
    return genes, exons


def union_intervals(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def sum_bigwig_over_intervals(bw, intervals):
    total = 0.0
    for start, end in intervals:
        for item_start, item_end, value in bw.intervals("chr12", start, end) or ():
            overlap = max(0, min(end, item_end) - max(start, item_start))
            total += overlap * value
    return total


def main():
    genes, exons = read_genes_and_exons()
    quant = pd.read_csv(QUANT, sep="\t", usecols=["gene_id", "expected_count", "TPM"])
    quant = quant.set_index("gene_id")
    rows = []
    with pyBigWig.open(str(PLUS)) as plus, pyBigWig.open(str(MINUS)) as minus:
        for gene_id, info in genes.items():
            if gene_id not in quant.index or not exons[gene_id]:
                continue
            merged_exons = union_intervals(exons[gene_id])
            exon_bp = sum(end - start for start, end in merged_exons)
            bw = plus if info["strand"] == "+" else minus
            integrated = sum_bigwig_over_intervals(bw, merged_exons)
            rows.append({
                "gene_id": gene_id,
                "gene_name": info["gene_name"],
                "strand": info["strand"],
                "exon_union_bp": exon_bp,
                "exon_integrated_signal": integrated,
                "mean_exon_signal": integrated / exon_bp,
                "encode_expected_count": float(quant.at[gene_id, "expected_count"]),
                "encode_TPM": float(quant.at[gene_id, "TPM"]),
            })
    comparison = pd.DataFrame(rows).sort_values("gene_id")
    if comparison.empty:
        raise RuntimeError("No matching chr12 protein-coding genes were found")
    comparison.to_csv(OUT, sep="\t", index=False, float_format="%.10g")
    print(f"Wrote {len(comparison):,} chr12 protein-coding genes to {OUT}")
    print(comparison.loc[comparison.gene_name == "GAPDH"].to_string(index=False))


if __name__ == "__main__":
    main()
