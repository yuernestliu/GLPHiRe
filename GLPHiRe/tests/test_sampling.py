"""Offline checks on toy strings and fixtures. No external jobs or KMeans calls."""
import io
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from glphire_supply import cluster as cluster
from glphire_supply import genPep as gen


class SamplingTests(unittest.TestCase):
    def test_terminal_match_returns_list(self):
        self.assertEqual(gen.find_all("XXX", "X"), [0, 1, 2])
        self.assertEqual(gen.find_all("", "X"), [])

    def test_stop_at_first_valid_span_and_fill_internal_gap(self):
        # After trimming, X-Y has an internal gap. A longer fragment cannot
        # extend that span, but a single character can fill the gap.
        draws = [["X"], ["Y"], ["ZZZ"], ["Z"]]
        with patch.object(gen.random, "choices", side_effect=draws) as pick:
            result = gen.genNewPeptide((3, 4), ["X","Y","ZZZ","Z"], [1]*4,
                                       {"X":[0], "Y":[2], "ZZZ":[1], "Z":[1]}, disp=False)
        self.assertEqual(result, "XZY")
        self.assertEqual(pick.call_count, 4)

    def test_exclude_pool_and_duplicate_entries(self):
        with patch.object(gen, "genNewPeptide", side_effect=["X", "Y", "Y", "Z"]):
            self.assertEqual(gen.genNewPips([None]*4, ["X"], N=2), ["Y", "Z"])

    def test_stalled_draws_produce_an_error(self):
        with patch.object(gen, "MAX_STALLED_DRAWS", 3):
            with self.assertRaisesRegex(RuntimeError, "placement"):
                gen.genNewPeptide((2,2), ["X"], [1], {"X":[0]}, disp=False)
            with patch.object(gen, "genNewPeptide", return_value="X"):
                with self.assertRaisesRegex(RuntimeError, "duplicate"):
                    gen.genNewPips([None]*4, ["X"], N=1)

    def test_checked_clustalo_failure(self):
        failure = subprocess.CalledProcessError(1, ["clustalo"], stderr="test failure")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            with patch.object(cluster.subprocess, "run", side_effect=failure):
                with self.assertRaisesRegex(RuntimeError, "test failure"):
                    cluster.run_clustalo(path/"input file", path/"out", path/"dist")

    def test_distance_profiles(self):
        with patch("builtins.open", return_value=io.StringIO("2\nseq0 0 1\nseq1 1 0\n")):
            np.testing.assert_array_equal(cluster.load_distance_matrix("data", 2), [[0,1],[1,0]])
        for bad in ("2\nseq1 0 1\nseq0 1 0\n", "2\nseq0 0 nan\nseq1 1 0\n",
                    "2\nseq0 0 1\n", "3\n"):
            with patch("builtins.open", return_value=io.StringIO(bad)), self.assertRaises(ValueError):
                cluster.load_distance_matrix("data", 2)

    def test_small_cluster_rejected(self):
        df = pd.DataFrame({"Cluster":[1], "Sequence":["AA"]})
        with self.assertRaisesRegex(ValueError, "Undersized"):
            cluster.select_random_sequences(df, 2)

    def test_fallback_allows_original_residue(self):
        df = pd.DataFrame({"Cluster":[1], "Sequence":["AA"]})
        with patch.object(cluster.random, "random", return_value=.9), \
             patch.object(cluster.random, "randint", return_value=0) as position, \
             patch.object(cluster.random, "choice", return_value="A") as aa:
            output, flags = cluster.generate_new_peps(df, 1)
        position.assert_called_once_with(0,1)
        aa.assert_called_once_with(cluster.AMINO_ACIDS)
        self.assertEqual((output, flags), (["AA","AA"], [False,True]))

    def test_independent_multiple_positions(self):
        df = pd.DataFrame({"Cluster":[1], "Sequence":["AAA"]})
        with patch.object(cluster.random, "random", side_effect=[.32,.34,.05]), \
             patch.object(cluster.random, "choice", return_value="G"):
            self.assertEqual(cluster.mutate_random_sequence(df), ["GAG"])


if __name__ == "__main__":
    unittest.main()
