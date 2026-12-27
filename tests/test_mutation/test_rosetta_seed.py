"""
Tests for Rosetta RNG seeding.
------------------------------
Rosetta's packer is stochastic, so two identical ΔΔG runs produced different
numbers and nothing recorded which run was which. ``--replicates`` existed
precisely because the values move, but there was no seed flag, no
``-constant_seed``, and no record of a seed in any output -- while the
docking side had all three.

PyRosetta is stubbed by conftest.py; these tests check the flags and the
provenance column, not any energy.

Run from the project root:
    pytest tests/test_mutation/test_rosetta_seed.py
"""

import argparse
import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from mutadock.mutation import ddg_calc, helpers


class TestRosettaInitFlags(unittest.TestCase):

    def test_default_seed_is_pinned(self):
        flags = helpers.rosetta_init_flags()
        self.assertIn("-constant_seed", flags)
        self.assertIn(f"-jran {helpers.DEFAULT_ROSETTA_SEED}", flags)

    def test_explicit_seed_is_used(self):
        self.assertIn("-jran 1234", helpers.rosetta_init_flags(1234))

    def test_none_means_unseeded(self):
        flags = helpers.rosetta_init_flags(None)
        self.assertNotIn("-constant_seed", flags)
        self.assertNotIn("-jran", flags)

    def test_mute_all_is_always_present(self):
        for seed in (None, 0, 19, 1234):
            self.assertIn("-mute all", helpers.rosetta_init_flags(seed))

    def test_seed_zero_is_pinned_not_dropped(self):
        """0 is a legitimate seed here; the CLI maps its 0 to None before this."""
        self.assertIn("-jran 0", helpers.rosetta_init_flags(0))


class TestInitRosetta(unittest.TestCase):

    def test_initialises_once_with_the_flag_string(self):
        import sys

        rosetta = sys.modules["pyrosetta"]
        rosetta.init.reset_mock()
        helpers.init_rosetta(99)
        rosetta.init.assert_called_once_with(helpers.rosetta_init_flags(99))

    def test_second_call_is_ignored(self):
        import sys

        rosetta = sys.modules["pyrosetta"]
        rosetta.init.reset_mock()
        helpers.init_rosetta(99)
        helpers.init_rosetta(99)
        rosetta.init.assert_called_once()

    def test_conflicting_second_seed_warns(self):
        """Rosetta keeps the flags it started with; say so rather than lie."""
        import sys

        rosetta = sys.modules["pyrosetta"]
        rosetta.init.reset_mock()
        helpers.init_rosetta(1)
        with self.assertLogs(helpers.logger, level="WARNING") as captured:
            helpers.init_rosetta(2)
        self.assertIn("already initialised", "\n".join(captured.output))
        rosetta.init.assert_called_once()


class TestSeedCliArg(unittest.TestCase):

    def _parse(self, argv):
        parser = argparse.ArgumentParser()
        helpers.add_ddg_protocol_args(parser)
        return parser.parse_args(argv)

    def test_default_is_the_documented_constant(self):
        args = self._parse([])
        self.assertEqual(args.rosetta_seed, helpers.DEFAULT_ROSETTA_SEED)
        self.assertEqual(
            helpers.resolve_ddg_params(args)["rosetta_seed"],
            helpers.DEFAULT_ROSETTA_SEED,
        )

    def test_explicit_seed_reaches_the_params(self):
        args = self._parse(["--seed", "7"])
        self.assertEqual(helpers.resolve_ddg_params(args)["rosetta_seed"], 7)

    def test_zero_means_unseeded(self):
        args = self._parse(["--seed", "0"])
        self.assertIsNone(helpers.resolve_ddg_params(args)["rosetta_seed"])


class TestSeedRecordedInCsv(unittest.TestCase):
    """A seed nobody records is not provenance."""

    _FIELDS = ["sr", "pdb", "chain", "position", "wtAA", "prAA", "wtProb", "prProb"]

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.pdb = str(self.tmpdir / "wt.pdb")
        Path(self.pdb).touch()
        self.in_csv = str(self.tmpdir / "mutations.csv")
        self.out_csv = str(self.tmpdir / "ddg.csv")
        with open(self.in_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=self._FIELDS)
            w.writeheader()
            w.writerow(
                {
                    "sr": 1,
                    "pdb": "test",
                    "chain": "A",
                    "position": 10,
                    "wtAA": "ALA",
                    "prAA": "GLY",
                    "wtProb": 0.02,
                    "prProb": 0.01,
                }
            )

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _run(self, **kw):
        pose = MagicMock()
        info = MagicMock()
        info.pdb2pose.return_value = 5
        pose.pdb_info.return_value = info
        with (
            patch("mutadock.mutation.ddg_calc.pose_from_pdb", return_value=pose),
            patch("mutadock.mutation.ddg_calc.backup"),
            patch("mutadock.mutation.ddg_calc.in_directory"),
            patch("mutadock.mutation.predict_ddG.get_scorefxn", MagicMock()),
            patch("mutadock.mutation.predict_ddG.wt_reference_score", return_value=0.0),
            patch(
                "mutadock.mutation.predict_ddG.apply_mutations",
                return_value=MagicMock(),
            ),
            patch(
                "mutadock.mutation.predict_ddG.summarize_ddg",
                return_value={
                    "ddG_value": -1.0,
                    "ddG_sd": 0.0,
                    "ddG_kcal": -0.34,
                    "n_replicates": 1,
                },
            ),
            patch("mutadock.mutation.predict_ddG.protocol_label", return_value="min"),
        ):
            ddg_calc.calc_ddg(
                pdb_file=self.pdb, in_file=self.in_csv, out_file=self.out_csv, **kw
            )
        with open(self.out_csv, newline="") as f:
            return list(csv.DictReader(f))

    def test_default_seed_is_written(self):
        rows = self._run()
        self.assertEqual(rows[0]["rosetta_seed"], str(helpers.DEFAULT_ROSETTA_SEED))

    def test_explicit_seed_is_written(self):
        rows = self._run(rosetta_seed=4242)
        self.assertEqual(rows[0]["rosetta_seed"], "4242")

    def test_unseeded_run_records_an_empty_cell(self):
        """Empty says 'not pinned'; a number would claim reproducibility."""
        rows = self._run(rosetta_seed=None)
        self.assertEqual(rows[0]["rosetta_seed"], "")

    def test_seed_reaches_rosetta_init(self):
        import sys

        rosetta = sys.modules["pyrosetta"]
        rosetta.init.reset_mock()
        self._run(rosetta_seed=4242)
        rosetta.init.assert_called_once_with(helpers.rosetta_init_flags(4242))


if __name__ == "__main__":
    unittest.main()


class TestSeedFlagDoesNotCollide(unittest.TestCase):
    """md_quick runs ΔΔG *and* docking, so it carries two independent seeds.

    Adding the Rosetta --seed to the shared ΔΔG parser broke md_quick twice
    over: argparse refused the duplicate option string, and resolve_ddg_params'
    "seed" key collided with run_quick's Vina `seed` parameter. Both were
    invisible to the mutation tests and only surfaced in the GUI's parser
    introspection.
    """

    def test_quick_builds_a_parser_with_both_seeds(self):
        import importlib

        quick = importlib.import_module("mutadock.quick")
        parser = quick.build_parser()
        opts = {s for a in parser._actions for s in a.option_strings}
        self.assertIn("--seed", opts)
        self.assertIn("--rosetta-seed", opts)

    def test_the_two_seeds_are_independent(self):
        import importlib

        quick = importlib.import_module("mutadock.quick")
        args = quick.build_parser().parse_args(
            [
                "--pdb-id",
                "4QJR",
                "-m",
                "A:386:H",
                "--ligand-code",
                "STI",
                "--seed",
                "5",
                "--rosetta-seed",
                "77",
            ]
        )
        self.assertEqual(args.seed, 5)
        self.assertEqual(args.rosetta_seed, 77)

    def test_resolved_params_do_not_shadow_the_vina_seed(self):
        import importlib

        quick = importlib.import_module("mutadock.quick")
        args = quick.build_parser().parse_args(
            [
                "--pdb-id",
                "4QJR",
                "-m",
                "A:386:H",
                "--ligand-code",
                "STI",
                "--seed",
                "5",
                "--rosetta-seed",
                "77",
            ]
        )
        self.assertNotIn("seed", helpers.resolve_ddg_params(args))
