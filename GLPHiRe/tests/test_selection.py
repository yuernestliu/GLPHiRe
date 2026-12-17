"""Offline tests for filtering, feedback and stopping rules."""

import contextlib
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

import GLPHiRe_main as main
from collect_leaders import collect
from glphire_supply.scoring import RECEPTORS, feedback_sequence, rank_candidates, reference_limits

ROOT = Path(__file__).resolve().parents[1]


def raw_scores(*triples):
    return pd.DataFrame(
        [(f"id{i}", f"candidate{i}", *triple) for i, triple in enumerate(triples)],
        columns=["ID", "peptides", *RECEPTORS],
    )


REFS = raw_scores((-100, -100, -100), (-50, -50, -50))


class TestScores(unittest.TestCase):
    def test_raw_prefilter_before_normalization(self):
        raw = raw_scores((-50, -75, -150), (-100, -49.9, -120), (400, -100, -100))
        result = rank_candidates(raw, REFS, .9)
        self.assertEqual(result.ID.tolist(), ["id0"])
        self.assertEqual(result.iloc[0][RECEPTORS[2]], 1.5)

    def test_no_intermediate_rounding_and_inclusive_cutoff(self):
        raw = raw_scores((-89.99, -90, -90), (-80, -90, -100))
        result = rank_candidates(raw, REFS, .9)
        self.assertEqual(result.eligible.tolist(), [True, False])
        self.assertEqual(feedback_sequence(result), "candidate1")

    def test_order_and_ties(self):
        raw = raw_scores((-92,)*3, (-95,)*3, (-95,)*3)
        result = rank_candidates(raw, REFS, .9)
        self.assertEqual(result.ID.tolist(), ["id1", "id2", "id0"])
        self.assertEqual(feedback_sequence(result), "candidate1")

    def test_no_hit_no_feedback(self):
        for score in [-49, -88]:
            result = rank_candidates(raw_scores((score,)*3), REFS, .9)
            self.assertIsNone(feedback_sequence(result))

    def test_invalid_inputs(self):
        for score in [float("nan"), float("inf")]:
            with self.assertRaises(ValueError):
                rank_candidates(raw_scores((score,)*3), REFS, .9)
        for score in [0, 1]:
            with self.assertRaises(ValueError):
                reference_limits(raw_scores((score,)*3))

    def test_distributed_inputs(self):
        params = main.read_parameters(ROOT / "parameters.txt")
        self.assertEqual([params[k] for k in ("N_newPiptide", "N_for_docking", "N_putBack",
                                               "threshold", "max_peptide_count", "max_iterations")],
                         [10000, 10, 1, .9, 10, 7])
        self.assertEqual(params["reference_file"], "seed_scores_S1.csv")
        expected = {"seed_scores_S1.csv": [(-48.783,75.425), (-217.85,236.072), (-303.249,338.807)],
                    "docking_scores_origin.csv": [(-6.66,75.425), (-209.72,236.072), (-303.249,353.082)]}
        with contextlib.redirect_stdout(StringIO()):
            for panel, pairs in expected.items():
                params["reference_file"] = panel
                seq, weights, refs = main.load_inputs(params)
                self.assertEqual(len(seq), 9)
                self.assertEqual(weights, [100]*3 + [125]*2 + [150]*4)
                limits = reference_limits(refs)
                self.assertEqual([tuple(map(float, limits[r])) for r in RECEPTORS], pairs)


class TestSearch(unittest.TestCase):
    def simulate(self, rounds, max_count):
        observed = []

        def iteration(pool, weights, limit, params, i, name):
            observed.append((list(pool), list(weights)))
            raw = raw_scores(*[(value,)*3 for value in rounds[i]])
            return raw, pd.Series(.8, index=raw.ID)

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            settings = main.read_parameters(ROOT / "parameters.txt")
            settings.update(csv_file=ROOT / "GLP1.csv", reference_file=ROOT / "seed_scores_S1.csv",
                            max_peptide_count=max_count)
            source = ROOT / "parameters.txt"
            with patch.object(main, "read_parameters", return_value=settings), \
                    patch.object(main, "load_inputs", return_value=(["seed"], [100], REFS)), \
                    patch.object(main, "run_iteration", side_effect=iteration), \
                    patch.object(main, "Path", side_effect=lambda s: root / s), \
                    contextlib.redirect_stdout(StringIO()):
                path = main.run_search("sample", source)
                with self.assertRaises(FileExistsError):
                    main.run_search("sample", source)
            summary = pd.read_csv(path.parent / "sample_appendix/iteration_summary.csv")
            if len(rounds) == 7:
                leaders, unique = collect(["sample"], root=path.parent)
                self.assertTrue(leaders.empty)
                self.assertTrue(unique.empty)
            else:
                with self.assertRaisesRegex(ValueError, "stopping condition"):
                    collect(["sample"], root=path.parent)
            return observed, pd.read_csv(path), summary

    def test_feedback_and_stop_after_whole_iteration(self):
        observed, hits, summary = self.simulate([[-89], [-92, -96], [-97, -95]], 3)
        self.assertEqual(observed, [(["seed"], [100]), (["seed"], [100]),
                                    (["seed", "candidate1"], [100, 90])])
        self.assertEqual(summary.accumulated.tolist(), [0, 2, 4])
        self.assertTrue(pd.isna(summary.feedback_sequence.iloc[0]))
        self.assertEqual(hits.average_score.tolist(), [.97, .96, .95, .92])

    def test_collector_keeps_eligibility_and_best_occurrence(self):
        import shutil
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for index, score in enumerate([.87, .94]):
                directory = root / f"run{index}_appendix"
                directory.mkdir()
                for src, dst in [("parameters.txt","parameters.txt"), ("GLP1.csv","seeds.csv"),
                                 ("seed_scores_S1.csv","reference.csv")]:
                    shutil.copyfile(ROOT / src, directory / dst)
                summaries = []
                for i in range(7):
                    hit = int(score >= .9)
                    top = pd.DataFrame([{"ID": f"id{i}", "iteration": i, "peptides": "shared",
                                         "average_score": score, "eligible": bool(hit)}])
                    top.to_csv(directory / f"docking_normalize_{i}.csv", index=False)
                    summaries.append(dict(iteration=i, accumulated=(i+1)*hit, prefiltered=1,
                                          leader_id=f"id{i}", leader_sequence="shared"))
                pd.DataFrame(summaries).to_csv(directory / "iteration_summary.csv", index=False)
            full, unique = collect(["run0", "run1"], root=root)
            self.assertEqual(len(full), 14)
            self.assertEqual(full.eligible.sum(), 7)
            self.assertEqual(unique.run.tolist(), ["run1"])
            (directory / "reference.csv").write_text("different", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "identical"):
                collect(["run0", "run1"], root=root)

    def test_stop_at_seven_empty_iterations(self):
        observed, hits, summary = self.simulate([[-40]] * 7, 10)
        self.assertEqual(len(observed), 7)
        self.assertTrue(hits.empty)
        self.assertTrue(summary.leader_id.isna().all())


if __name__ == "__main__":
    unittest.main()
