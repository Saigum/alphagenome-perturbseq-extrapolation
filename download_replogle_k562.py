"""Download and verify Replogle et al. K562 genome-scale pseudobulk matrices.

Source: https://api.figshare.com/v2/articles/20029387
The authors call these files "raw_bulk" and "normalized_bulk". They are
aggregations of Perturb-seq single-cell profiles by perturbation, not separate
bulk RNA-seq libraries.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import requests


ARTICLE_URL = "https://api.figshare.com/v2/articles/20029387"
NAMES = (
    "K562_gwps_raw_bulk_01.h5ad",
    "K562_gwps_normalized_bulk_01.h5ad",
)
DEST = Path(__file__).resolve().parent / "data" / "replogle_k562"


def download(file_record: dict, session: requests.Session) -> Path:
    name = file_record["name"]
    target = DEST / name
    partial = DEST / (name + ".part")
    expected_size = file_record["size"]
    expected_md5 = file_record["computed_md5"] or file_record["supplied_md5"]

    if target.exists():
        digest = hashlib.md5(target.read_bytes()).hexdigest()
        if target.stat().st_size == expected_size and digest == expected_md5:
            print(f"Already verified: {target}", flush=True)
            return target
        raise RuntimeError(f"Existing file failed size/MD5 check: {target}")

    resume = partial.stat().st_size if partial.exists() else 0
    headers = {"Range": f"bytes={resume}-"} if resume else {}
    with session.get(file_record["download_url"], headers=headers, stream=True, timeout=(30, 120)) as response:
        response.raise_for_status()
        if resume and response.status_code != 206:
            # The server ignored Range; start clean rather than appending duplicate bytes.
            resume = 0
            partial.unlink()
        mode = "ab" if resume else "wb"
        print(f"Downloading {name} ({expected_size / 1e6:.1f} MB)...", flush=True)
        with partial.open(mode) as handle:
            for chunk in response.iter_content(chunk_size=8 * 1024 * 1024):
                if chunk:
                    handle.write(chunk)

    actual_size = partial.stat().st_size
    digest = hashlib.md5()
    with partial.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    actual_md5 = digest.hexdigest()
    if actual_size != expected_size or actual_md5 != expected_md5:
        raise RuntimeError(
            f"Verification failed for {name}: size={actual_size}, MD5={actual_md5}; "
            f"expected size={expected_size}, MD5={expected_md5}"
        )
    partial.rename(target)
    print(f"Verified {target}: {actual_size} bytes, MD5 {actual_md5}", flush=True)
    return target


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        response = session.get(ARTICLE_URL, timeout=30)
        response.raise_for_status()
        article = response.json()
        selected = {f["name"]: f for f in article["files"] if f["name"] in NAMES}
        if set(selected) != set(NAMES):
            raise RuntimeError(f"Missing expected files: {set(NAMES) - set(selected)}")
        paths = [download(selected[name], session) for name in NAMES]
    metadata = {
        "source_article": article["url_public_html"],
        "source_api": ARTICLE_URL,
        "doi": article["doi"],
        "description": "K562 genome-scale Perturb-seq pseudobulk; rows are perturbation groups, not independent bulk RNA-seq libraries.",
        "files": [
            {
                "name": p.name,
                "size": selected[p.name]["size"],
                "md5": selected[p.name]["computed_md5"] or selected[p.name]["supplied_md5"],
                "download_url": selected[p.name]["download_url"],
            }
            for p in paths
        ],
    }
    (DEST / "source_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
