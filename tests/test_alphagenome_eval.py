import random
import unittest

import numpy as np
import pandas as pd

from alphagenome_eval.annotations import Gene, choose_coding_deletion, merge_intervals
from alphagenome_eval.signal import exon_signal, select_strand_track


class TestCoordinates(unittest.TestCase):
    def test_union_and_exon_sum(self):
        exons = merge_intervals([(102, 105), (104, 107), (109, 111)])
        self.assertEqual(exons, [(102, 107), (109, 111)])
        total, mean, length = exon_signal(np.arange(20), exons, 100)
        self.assertEqual((total, length), (39.0, 7))
        self.assertAlmostEqual(mean, 39 / 7)

    def test_strand_track(self):
        metadata = pd.DataFrame({"name": ["other", "EFO:0002067 polyA plus RNA-seq",
                                          "EFO:0002067 polyA plus RNA-seq"],
                                 "strand": ["+", "+", "-"]})
        self.assertEqual(select_strand_track(metadata, "+"), 1)
        self.assertEqual(select_strand_track(metadata, "-"), 2)

    def test_deletion_inside_early_cds(self):
        gene = Gene("ENSG", "GENE", "chr1", 100, 1000, "+", "protein_coding")
        gene.coding_by_transcript = {"ENST": [(200, 500), (600, 900)]}
        position, transcript = choose_coding_deletion(gene, random.Random(17))
        self.assertEqual(transcript, "ENST")
        self.assertTrue(230 <= position < 500)


if __name__ == "__main__":
    unittest.main()
