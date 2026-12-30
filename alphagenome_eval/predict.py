"""GPU worker: public AlphaGenome fold-0 weights and K562 RNA-seq track."""

from __future__ import annotations

import argparse
import csv
import json
import time
from collections import Counter
from pathlib import Path

from . import WINDOW
from .signal import TRACK_NAME, exon_signal, select_strand_track


FIELDS = ["job_id", "target_gene_id", "gene_id", "symbol", "is_target",
          "chrom", "window_start", "window_end", "deletion_position_0based",
          "reference_base", "coding_transcript", "track", "strand", "exon_bp",
          "reference_exon_sum", "alternate_exon_sum", "reference_exon_mean",
          "alternate_exon_mean", "observed_cpm", "control_cpm"]


def run(manifest: Path, output: Path, max_jobs: int | None) -> None:
    # Import here so preparation and scoring run without the GPU dependencies.
    from alphagenome.data import genome
    from alphagenome_research.model import dna_model

    model = dna_model.create_from_huggingface("fold_0")
    fasta = model._get_fasta_extractor(dna_model.Organism.HOMO_SAPIENS)
    output.parent.mkdir(parents=True, exist_ok=True)
    completed_rows = Counter()
    if output.exists():
        with output.open(newline="") as handle:
            completed_rows.update(row["job_id"] for row in csv.DictReader(handle, delimiter="\t"))
    with manifest.open() as jobs, output.open("a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        if output.stat().st_size == 0:
            writer.writeheader()
        for index, line in enumerate(jobs):
            if max_jobs is not None and index >= max_jobs:
                break
            job = json.loads(line)
            existing = completed_rows[job["job_id"]]
            if existing == len(job["genes"]):
                continue
            if existing:
                raise RuntimeError(
                    f"Partial output for {job['job_id']}: {existing}/{len(job['genes'])} rows. "
                    "Remove its partial rows from predictions.tsv before resuming."
                )
            start, end = job["window_start"], job["window_end"]
            started = time.monotonic()
            if end - start != WINDOW:
                raise ValueError(f"Bad 1 MiB window in {job['job_id']}")
            pos = job["deletion_position_0based"]
            base = fasta.extract(genome.Interval(job["chrom"], pos, pos + 1)).upper()
            if len(base) != 1 or base not in "ACGT":
                raise ValueError(f"Non-ACGT reference at {job['chrom']}:{pos}")
            interval = genome.Interval(job["chrom"], start, end)
            variant = genome.Variant(job["chrom"], pos + 1, base, "")
            result = model.predict_variant(
                interval=interval, variant=variant,
                ontology_terms=["EFO:0002067"],
                requested_outputs=[dna_model.OutputType.RNA_SEQ],
            )
            reference, alternate = result.reference.rna_seq, result.alternate.rna_seq
            if reference.resolution != 1 or alternate.resolution != 1:
                raise ValueError("Expected 1-bp RNA-seq output")
            for gene in job["genes"]:
                track_idx = select_strand_track(reference.metadata, gene["strand"])
                alt_idx = select_strand_track(alternate.metadata, gene["strand"])
                ref_sum, ref_mean, exon_bp = exon_signal(
                    reference.values[:, track_idx], gene["exons"], start)
                alt_sum, alt_mean, alt_bp = exon_signal(
                    alternate.values[:, alt_idx], gene["exons"], start)
                if exon_bp != alt_bp:
                    raise AssertionError("Reference and alternate exon lengths differ")
                writer.writerow({
                    "job_id": job["job_id"], "target_gene_id": job["target_gene_id"],
                    "gene_id": gene["gene_id"], "symbol": gene["symbol"],
                    "is_target": gene["is_target"], "chrom": job["chrom"],
                    "window_start": start, "window_end": end,
                    "deletion_position_0based": pos, "reference_base": base,
                    "coding_transcript": job["coding_transcript"],
                    "track": TRACK_NAME, "strand": gene["strand"], "exon_bp": exon_bp,
                    "reference_exon_sum": ref_sum, "alternate_exon_sum": alt_sum,
                    "reference_exon_mean": ref_mean, "alternate_exon_mean": alt_mean,
                    "observed_cpm": gene["observed_cpm"], "control_cpm": gene["control_cpm"],
                })
            handle.flush()
            print(f"Completed {index + 1}: {job['job_id']} ({len(job['genes'])} genes) "
                  f"in {time.monotonic() - started:.1f}s", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", default="runs/alphagenome/jobs.jsonl", type=Path)
    parser.add_argument("--output", default="runs/alphagenome/predictions.tsv", type=Path)
    parser.add_argument("--max-jobs", type=int)
    args = parser.parse_args()
    run(args.manifest, args.output, args.max_jobs)


if __name__ == "__main__":
    main()
