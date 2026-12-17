"""Offline checks. No structure prediction, refinement or server access."""

import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from glphire_supply import Dssp as dssp
from glphire_supply import RoseTTA as refine


class StructureChecks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_rank1_and_mutation_label(self):
        def fake_predict(command, check):
            self.assertTrue(check)
            output = Path(command[-1])
            output.mkdir()
            stem = Path(command[-2]).stem
            (output / f"{stem}_relaxed_rank_001_example.pdb").write_text("rank1")
            (output / f"{stem}_relaxed_rank_002_example.pdb").write_text("rank2")

        with patch.object(dssp, "_appendix", return_value=self.root), \
             patch.object(subprocess, "run", side_effect=fake_predict):
            peptides = dssp.run_colabfold(["AG", "AS"], [False, True], 1, "test")
        self.assertEqual(peptides, {"peptide1_0": "AG", "peptide1_1_mutated": "AS"})
        for pid in peptides:
            self.assertEqual((self.root / "pdb_rank" / f"{pid}_rank.pdb").read_text(), "rank1")

    def test_prediction_without_rank1_fails(self):
        with patch.object(dssp, "_appendix", return_value=self.root), patch.object(subprocess, "run"):
            with self.assertRaisesRegex(ValueError, "rank-1"):
                dssp.run_colabfold(["AG"], [False], 0, "test")

    def test_zero_helicity_and_missing_assignments(self):
        peptides = {"peptide1_0": "AGA", "peptide1_1": "SA"}
        records = [
            ["peptide1_0_rank", "A", 1, "A", "H", 0],
            ["peptide1_0_rank", "A", 2, "G", "G", 0],
            ["peptide1_1_rank", "A", 1, "S", "I", 0],
            ["peptide1_1_rank", "A", 2, "A", "-", 0],
        ]
        with patch.object(dssp, "_appendix", return_value=self.root):
            table = dssp.analyze_dssp_results(1, "test", peptides, records)
            self.assertEqual(table.helix.tolist(), [0.5, 0.0])
            self.assertEqual(dssp.create_helixpool(1, table, 1, "test"), {"peptide1_0": "AGA"})
            with self.assertRaisesRegex(ValueError, "missing"):
                dssp.analyze_dssp_results(1, "test", peptides, records[:2])

    def test_exactly_100_finite_model_totals(self):
        for j in range(1, 100):
            (self.root / f"combined_protein_0001_{j:04d}.pdb").write_text(f"I_sc -999\nscore -{j}\n")
        with self.assertRaisesRegex(ValueError, "found 99"):
            refine.extract_scores_from_pdbs(self.root)
        last = self.root / "combined_protein_0001_0100.pdb"
        last.write_text("#BEGIN_POSE_ENERGIES_TABLE model.pdb\nlabel fa_atr total\n"
                        "pose -999 -101.2\n#END_POSE_ENERGIES_TABLE model.pdb\n")
        self.assertEqual(refine.extract_scores_from_pdbs(self.root), -101.2)
        for invalid in ("score nan", "score inf", "score 0\nscore 1", "I_sc -999"):
            last.write_text(invalid)
            with self.assertRaises(ValueError):
                refine.extract_scores_from_pdbs(self.root)

    def test_external_commands_have_independent_directories(self):
        before = Path.cwd()
        calls = []

        def fake_run(command, cwd, check):
            calls.append((command, cwd))
            self.assertTrue(check)
            if "-flexpep_prepack" in command:
                (cwd / "combined_protein_0001.pdb").write_text("test")
            if "-pep_refine" in command:
                (cwd / "decoys.silent").write_text("test")

        env = {"ROSETTA_BIN": str(self.root / "bin tools"), "ROSETTA_DATABASE": str(self.root / "db")}
        with patch.dict(os.environ, env), patch.object(subprocess, "run", side_effect=fake_run):
            for run in ("a", "b"):
                path = self.root / run
                path.mkdir()
                (path / "combined_protein.pdb").write_text("test")
                refine.dock_files(path)
                for cmd, cwd in calls[-3:]:
                    self.assertEqual(cwd, path.resolve())
                    self.assertEqual(Path(cmd[0]).parent, (self.root / "bin tools").resolve())
                    self.assertEqual(cmd[1:3], ["-database", str((self.root / "db").resolve())])
                self.assertEqual(calls[-2][0][-2:], ["-nstruct", "100"])
        self.assertEqual(Path.cwd(), before)


if __name__ == "__main__":
    unittest.main()
