"""Read GRCh38 GENCODE genes in 0-based, half-open coordinates."""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from dataclasses import dataclass, field


ATTR = re.compile(r'([\w]+) "([^"]*)"')


@dataclass
class Gene:
    gene_id: str
    symbol: str
    chrom: str
    start: int
    end: int
    strand: str
    gene_type: str
    exons: list[tuple[int, int]] = field(default_factory=list)
    coding_by_transcript: dict[str, list[tuple[int, int]]] = field(default_factory=lambda: defaultdict(list))


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [tuple(pair) for pair in merged]


def load_genes(gtf_path: str, selected_ids: set[str]) -> dict[str, Gene]:
    genes: dict[str, Gene] = {}
    with gzip.open(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in {"gene", "exon", "CDS"}:
                continue
            attrs = dict(ATTR.findall(fields[8]))
            gene_id = attrs.get("gene_id", "").split(".")[0]
            if gene_id not in selected_ids:
                continue
            start, end = int(fields[3]) - 1, int(fields[4])
            if fields[2] == "gene":
                genes[gene_id] = Gene(gene_id, attrs.get("gene_name", gene_id), fields[0],
                                      start, end, fields[6], attrs.get("gene_type", ""))
            elif gene_id in genes:
                if fields[2] == "exon":
                    genes[gene_id].exons.append((start, end))
                else:
                    tx = attrs.get("transcript_id", "").split(".")[0]
                    genes[gene_id].coding_by_transcript[tx].append((start, end))
    for gene in genes.values():
        gene.exons = merge_intervals(gene.exons)
        gene.coding_by_transcript = {
            tx: merge_intervals(parts) for tx, parts in gene.coding_by_transcript.items()
        }
    return genes


def choose_coding_deletion(gene: Gene, rng) -> tuple[int, str] | None:
    """Seeded position in an early, internal CDS base of the longest coding transcript."""
    if gene.gene_type != "protein_coding" or not gene.coding_by_transcript:
        return None
    tx, cds = max(gene.coding_by_transcript.items(),
                  key=lambda item: (sum(b-a for a, b in item[1]), item[0]))
    ordered = cds if gene.strand == "+" else list(reversed(cds))
    candidates: list[int] = []
    coding_length = sum(b-a for a, b in ordered)
    seen = 0
    for start, end in ordered:
        for pos in range(start + 10, end - 10):
            offset = seen + (pos - start if gene.strand == "+" else end - 1 - pos)
            if 30 <= offset < min(coding_length - 30, max(150, coding_length // 3)):
                candidates.append(pos)
        seen += end - start
    if not candidates:
        return None
    return int(rng.choice(candidates)), tx
