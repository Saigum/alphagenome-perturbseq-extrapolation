"""Download the exact ENCODE inputs used by the teaching notebook.

Run with a Python environment containing requests and pyBigWig.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pyBigWig
import requests


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SOURCE = DATA / "source"
REGION = {"chrom": "chr12", "start": 6_533_500, "end": 6_539_300, "assembly": "GRCh38"}

FILES = {
    "rna_plus": "ENCFF710RYW",  # ENCSR000AEL, replicate 2
    "rna_minus": "ENCFF886IDW",  # ENCSR000AEL, replicate 2
    "rna_gene_quant": "ENCFF201HGA",  # ENCSR000AEL, replicate 2, GRCh38/V24
    "gencode_v24_gtf": "ENCFF824ZKD",  # ENCODE GRCh38/V24 exon annotation
    "atac_signal": "ENCFF804AAS",  # ENCSR962TDN, replicate 1
    "atac_peaks": "ENCFF002NSV",  # ENCSR962TDN, replicate 1
    "cage_plus": "ENCFF662IFZ",  # ENCSR000CJN, replicate 1
    "cage_minus": "ENCFF748GUX",  # ENCSR000CJN, replicate 1
    "cage_tss": "ENCFF698DQS",  # ENCSR000CJN, pooled replicates
}


def get_file_metadata(session: requests.Session, accession: str) -> dict:
    url = f"https://www.encodeproject.org/files/{accession}/?format=json"
    response = session.get(url, timeout=60)
    response.raise_for_status()
    return response.json()


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download(session: requests.Session, metadata: dict) -> Path:
    accession = metadata["accession"]
    filename = Path(metadata["href"]).name
    destination = SOURCE / filename
    expected = metadata["md5sum"]
    if destination.exists() and md5(destination) == expected:
        print(f"Verified existing {filename}", flush=True)
        return destination

    url = "https://www.encodeproject.org" + metadata["href"]
    temporary = destination.with_suffix(destination.suffix + ".part")
    with session.get(url, stream=True, timeout=(30, 120)) as response:
        response.raise_for_status()
        with temporary.open("wb") as handle:
            for block in response.iter_content(chunk_size=1024 * 1024):
                if block:
                    handle.write(block)
    actual = md5(temporary)
    if actual != expected:
        temporary.unlink(missing_ok=True)
        raise ValueError(f"MD5 mismatch for {accession}: {actual} != {expected}")
    temporary.replace(destination)
    print(f"Downloaded and verified {filename} ({destination.stat().st_size:,} bytes)", flush=True)
    return destination


def export_bigwig_intervals(key: str, path: Path, output) -> int:
    count = 0
    with pyBigWig.open(str(path)) as bw:
        intervals = bw.intervals(REGION["chrom"], REGION["start"], REGION["end"]) or []
        for start, end, value in intervals:
            output.write(f"{key}\t{REGION['chrom']}\t{start}\t{end}\t{value:.8g}\n")
            count += 1
    return count


def export_bed_region(key: str, path: Path, output) -> int:
    import gzip

    count = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("track"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] != REGION["chrom"]:
                continue
            start, end = int(fields[1]), int(fields[2])
            if start < REGION["end"] and end > REGION["start"]:
                output.write(key + "\t" + line)
                count += 1
    return count


def main() -> None:
    SOURCE.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    metadata = {key: get_file_metadata(session, accession) for key, accession in FILES.items()}
    provenance_fields = (
        "accession", "dataset", "href", "md5sum", "file_size", "file_format",
        "file_format_type", "output_type", "assembly", "genome_annotation",
        "biological_replicates", "status",
    )
    provenance = {
        key: {**{field: item.get(field) for field in provenance_fields},
              "analysis_ids": [a.get("@id") for a in item.get("analyses", []) if isinstance(a, dict)]}
        for key, item in metadata.items()
    }
    (DATA / "source_metadata.json").write_text(
        json.dumps({"region": REGION, "files": provenance}, indent=2) + "\n"
    )
    paths = {key: download(session, item) for key, item in metadata.items()}

    with (DATA / "regional_signal.tsv").open("w") as output:
        output.write("track\tchrom\tstart\tend\tvalue\n")
        for key in ("rna_plus", "rna_minus", "atac_signal", "cage_plus", "cage_minus"):
            n = export_bigwig_intervals(key, paths[key], output)
            print(f"Extracted {n:,} {key} intervals", flush=True)

    for key in ("atac_peaks", "cage_tss"):
        with (DATA / f"{key}_region.tsv").open("w") as output:
            n = export_bed_region(key, paths[key], output)
            print(f"Extracted {n:,} {key} intervals", flush=True)


if __name__ == "__main__":
    main()
