"""Numerical operations shared by the GPU worker and local checks."""

from __future__ import annotations

import numpy as np


TRACK_NAME = "EFO:0002067 polyA plus RNA-seq"


def select_strand_track(metadata, strand: str) -> int:
    matches = np.flatnonzero(((metadata["name"] == TRACK_NAME) &
                              (metadata["strand"] == strand)).to_numpy())
    if len(matches) != 1:
        raise ValueError(f"Expected one K562 polyA RNA-seq {strand} track; found {len(matches)}")
    return int(matches[0])


def exon_signal(values, exons, window_start: int) -> tuple[float, float, int]:
    """Sum 1-bp signal over the union of exons, with no intronic bases."""
    total = 0.0
    length = 0
    for start, end in exons:
        left, right = start - window_start, end - window_start
        if left < 0 or right > len(values) or right <= left:
            raise ValueError("Gene exon lies outside the output window")
        total += float(np.sum(values[left:right], dtype=np.float64))
        length += right - left
    return total, total / length, length
