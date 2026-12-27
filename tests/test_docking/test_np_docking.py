"""
Tests for mutadock.docking.np_docking
------------------------------
All external docking helpers (prepare_receptor, prepare_ligand, dock_vina,
vina_split, add_score_to_csv, backup, read_config) are patched in
np_docking's own namespace so the real vina/meeko/pdbfixer packages
need not be installed.

Run from the project root:
    pytest tests/
"""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from mutadock.docking import np_docking
from mutadock.docking.exceptions import (
    DockingRunError,
    LigandPreparationError,
    ReceptorPreparationError,
)

# ---------------------------------------------------------------------------
# Helpers for prepare_inputs() — patch sys.argv
# ---------------------------------------------------------------------------


def _argv(*extra):
    """Build a sys.argv list for np_docking's argparse."""
    return ["np_dock"] + list(extra)


# ===========================================================================
# TestPrepareInputs
# ===========================================================================


class TestPrepareInputs(unittest.TestCase):
    """Tests for prepare_inputs() via sys.argv patching."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        # Create receptor and ligand text files
        self.rec_txt = str(self.tmpdir / "recs.txt")
        self.lig_txt = str(self.tmpdir / "ligs.txt")
        self.rec_pdb = str(self.tmpdir / "receptor.pdb")
        self.lig_sdf = str(self.tmpdir / "ligand.sdf")
        Path(self.rec_pdb).touch()
        Path(self.lig_sdf).touch()
        with open(self.rec_txt, "w") as f:
            f.write(self.rec_pdb + "\n")
        with open(self.lig_txt, "w") as f:
            f.write(self.lig_sdf + "\n")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_receptors_loaded_from_file(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt)):
            receptors, _, _, _, _, _, _, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertEqual(len(receptors), 1)
        self.assertIn("receptor.pdb", receptors[0])

    def test_ligands_loaded_from_file(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt)):
            _, ligands, _, _, _, _, _, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertEqual(len(ligands), 1)
        self.assertIn("ligand.sdf", ligands[0])

    def test_relative_paths_converted_to_absolute(self):
        # Write relative path into txt file
        rel_rec_txt = str(self.tmpdir / "rel_recs.txt")
        with open(rel_rec_txt, "w") as f:
            f.write("receptor.pdb\n")
        with patch("sys.argv", _argv("-r", rel_rec_txt, "-l", self.lig_txt)):
            receptors, _, _, _, _, _, _, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertTrue(Path(receptors[0]).is_absolute())

    def test_completed_filename_derived_from_stems(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt)):
            _, _, _, _, _, completed_name, _, _, _, _, _, _ = (
                np_docking.prepare_inputs()
            )
        self.assertIn("recs", completed_name)
        self.assertIn("ligs", completed_name)
        self.assertIn("completed", completed_name)

    def test_quiet_flag_defaults_to_false(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt)):
            _, _, _, _, quiet, _, _, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertFalse(quiet)

    def test_quiet_flag_set_when_passed(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt, "-q")):
            _, _, _, _, quiet, _, _, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertTrue(quiet)

    def test_ignore_existing_flag_set_when_passed(self):
        with patch("sys.argv", _argv("-r", self.rec_txt, "-l", self.lig_txt, "-i")):
            _, _, _, _, _, _, ignore, _, _, _, _, _ = np_docking.prepare_inputs()
        self.assertTrue(ignore)


# ===========================================================================
# TestNaisarg
# ===========================================================================


class TestNaisarg(unittest.TestCase):
    """Integration tests for the main np_docking() orchestration function."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.rec = str(self.tmpdir / "receptor.pdb")
        self.lig = str(self.tmpdir / "ligand.sdf")
        self.completed = str(self.tmpdir / "recs_ligs_completed.txt")
        # Minimal config file so naisarg() has center/box_size defined
        self.config = str(self.tmpdir / "config.txt")
        Path(self.rec).touch()
        Path(self.lig).touch()
        with open(self.config, "w") as f:
            f.write("center_x = 0.0\ncenter_y = 0.0\ncenter_z = 0.0\n")
            f.write("size_x = 30\nsize_y = 30\nsize_z = 30\n")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _prepare_inputs_return(self, ignore_existing=False):
        """A prepare_inputs() return value using this test's files."""
        # read_config returns strings; naisarg unpacks them for dock_vina
        return (
            [self.rec],
            [self.lig],
            self.config,  # config file path
            None,  # autosite
            True,  # quiet
            self.completed,
            ignore_existing,
            None,  # output_dir
            True,  # no_report
            None,  # seed (not given on the CLI -> config/default wins)
            7.0,  # ph
            False,  # keep_heterogens
        )

    def _all_patches(self):
        """Context manager that patches every vina_helper function in np_docking."""
        return (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch("mutadock.docking.np_docking.dock_vina", return_value=(True, "")),
            patch(
                "mutadock.docking.np_docking.vina_split",
                return_value=(-8.5, "out_ligand_1.sdf"),
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv",
                return_value=(True, "name"),
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        )

    def _run(self, **extra_patches):
        """Run naisarg() under all patches, optionally overriding some."""
        patches = list(self._all_patches())
        with (
            patches[0] as mock_pi,
            patches[1] as mock_rec,
            patches[2] as mock_lig,
            patches[3] as mock_dock,
            patches[4] as mock_split,
            patches[5] as mock_csv,
            patches[6] as mock_backup,
        ):
            np_docking.np_docking()
        return mock_pi, mock_rec, mock_lig, mock_dock, mock_split, mock_csv, mock_backup

    # ------------------------------------------------------------------ #
    # Workflow coverage                                                    #
    # ------------------------------------------------------------------ #

    def test_single_combination_docked(self):
        _, mock_rec, mock_lig, mock_dock, _, _, _ = self._run()
        mock_rec.assert_called_once()
        mock_lig.assert_called_once()
        mock_dock.assert_called_once()

    def test_vina_split_called_after_dock(self):
        _, _, _, _, mock_split, _, _ = self._run()
        mock_split.assert_called_once()

    def test_add_score_to_csv_called_after_split(self):
        _, _, _, _, _, mock_csv, _ = self._run()
        mock_csv.assert_called_once()

    def test_combination_written_to_completed_file(self):
        self._run()
        self.assertTrue(Path(self.completed).is_file())
        content = Path(self.completed).read_text()
        self.assertIn("receptor.pdb", content)
        self.assertIn("ligand.sdf", content)

    def test_completed_combination_not_docked_again(self):
        # Run once to populate the completed file
        self._run()
        # Second run: dock should NOT be called again
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock2,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        mock_dock2.assert_not_called()

    def test_ignore_existing_redocks_all(self):
        # Write a completed entry first
        Path(self.completed).write_text(f"('{self.rec}', '{self.lig}')\n")
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(ignore_existing=True),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        mock_dock.assert_called_once()

    # ------------------------------------------------------------------ #
    # Error / skip behaviour                                               #
    # ------------------------------------------------------------------ #

    def test_receptor_prep_failure_skips_combination(self):
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor",
                side_effect=ReceptorPreparationError("bad receptor"),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        mock_dock.assert_not_called()

    def test_ligand_prep_failure_skips_combination(self):
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand",
                side_effect=LigandPreparationError("bad ligand"),
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        mock_dock.assert_not_called()

    def test_docking_failure_skips_split_and_csv(self):
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._prepare_inputs_return(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina",
                side_effect=DockingRunError("vina error"),
            ),
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ) as mock_split,
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ) as mock_csv,
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        mock_split.assert_not_called()
        mock_csv.assert_not_called()

    # ------------------------------------------------------------------ #
    # Prepared-receptor name derivation (bug 2.5)                          #
    # ------------------------------------------------------------------ #

    def _run_with_receptor(self, receptor_path):
        """Run np_docking() for a single receptor and return the mocked
        prepare_receptor mock so its call args can be inspected."""
        prepare_inputs_return = (
            [receptor_path],
            [self.lig],
            self.config,  # config file path -> center/box_size defined
            None,  # autosite
            True,  # quiet
            self.completed,
            False,  # ignore_existing
            None,  # output_dir
            True,  # no_report
            None,  # seed (not given on the CLI -> config/default wins)
            7.0,  # ph
            False,  # keep_heterogens
        )
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=prepare_inputs_return,
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ) as mock_rec,
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        return mock_rec, mock_dock

    def test_prepared_receptor_name_for_pdb(self):
        rec_pdb = str(self.tmpdir / "prot.pdb")
        Path(rec_pdb).touch()
        mock_rec, mock_dock = self._run_with_receptor(rec_pdb)
        prepared = mock_rec.call_args.kwargs["output_pdbqt"]
        self.assertEqual(prepared, str(self.tmpdir / "prot.pdbqt"))
        # dock_vina receives the same prepared receptor as its first arg.
        self.assertEqual(mock_dock.call_args.args[0], prepared)

    def test_prepared_receptor_name_for_cif(self):
        rec_cif = str(self.tmpdir / "prot.cif")
        Path(rec_cif).touch()
        mock_rec, mock_dock = self._run_with_receptor(rec_cif)
        prepared = mock_rec.call_args.kwargs["output_pdbqt"]
        # A .cif input must yield <stem>.pdbqt, NOT prot.cifqt.
        self.assertEqual(prepared, str(self.tmpdir / "prot.pdbqt"))
        self.assertFalse(prepared.endswith(".cifqt"))
        self.assertEqual(mock_dock.call_args.args[0], prepared)

    # ------------------------------------------------------------------ #
    # Auto-box dimension tracks cluster radius (bug 2.14)                  #
    # ------------------------------------------------------------------ #

    def test_autobox_tracks_radius_not_floored(self):
        radius = 5.0
        prepare_inputs_return = (
            [self.rec],
            [self.lig],
            None,  # config -> use autosite path instead
            str(self.tmpdir / "autosite_cluster.pdb"),  # autosite PDB
            True,  # quiet
            self.completed,
            False,  # ignore_existing
            None,  # output_dir
            True,  # no_report
            None,  # seed (not given on the CLI -> config/default wins)
            7.0,  # ph
            False,  # keep_heterogens
        )
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=prepare_inputs_return,
            ),
            patch(
                "mutadock.docking.np_docking.calculate_geometric_center",
                return_value=(1.0, 2.0, 3.0),
            ),
            patch("mutadock.docking.np_docking.calculate_radius", return_value=radius),
            patch(
                "mutadock.docking.np_docking.prepare_receptor", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch(
                "mutadock.docking.np_docking.dock_vina", return_value=(True, "")
            ) as mock_dock,
            patch(
                "mutadock.docking.np_docking.vina_split", return_value=(-8.5, "f.sdf")
            ),
            patch(
                "mutadock.docking.np_docking.add_score_to_csv", return_value=(True, "n")
            ),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()

        box_size = mock_dock.call_args.kwargs["box_size"]
        expected = radius * 2 + np_docking.DEFAULT_BOX_MARGIN
        self.assertEqual(box_size, [expected, expected, expected])
        # Small cluster must NOT be blown up to the old >=100 A floor.
        self.assertLess(box_size[0], 100.0)


if __name__ == "__main__":
    unittest.main()


# ===========================================================================
# Failure isolation: one bad pair must not kill the batch, and a pair whose
# score never reached the CSV must not be marked complete.
# ===========================================================================


class TestBatchFailureIsolation(unittest.TestCase):
    """Regressions for two failure paths in np_docking()'s per-pair loop."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.rec_a = str(self.tmpdir / "receptorA.pdb")
        self.rec_b = str(self.tmpdir / "receptorB.pdb")
        self.lig = str(self.tmpdir / "ligand.sdf")
        self.completed = str(self.tmpdir / "recs_ligs_completed.txt")
        self.config = str(self.tmpdir / "config.txt")
        for p in (self.rec_a, self.rec_b, self.lig):
            Path(p).touch()
        Path(self.config).write_text(
            "center_x = 1.0\ncenter_y = 2.0\ncenter_z = 3.0\n"
            "size_x = 20\nsize_y = 20\nsize_z = 20\n"
        )

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _inputs(self):
        return (
            [self.rec_a, self.rec_b],
            [self.lig],
            self.config,
            None,  # autosite
            True,  # quiet
            self.completed,
            False,  # ignore_existing
            None,  # output_dir
            True,  # no_report
            None,  # seed
            7.0,  # ph
            False,  # keep_heterogens
        )

    def _run(self, split=None, add_csv=None):
        split = split or MagicMock(return_value=(-8.5, "out.sdf"))
        add_csv = add_csv or MagicMock(return_value=(True, "name"))
        with (
            patch(
                "mutadock.docking.np_docking.prepare_inputs",
                return_value=self._inputs(),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_receptor",
                return_value=(True, ""),
            ),
            patch(
                "mutadock.docking.np_docking.prepare_ligand", return_value=(True, "")
            ),
            patch("mutadock.docking.np_docking.dock_vina", return_value=(True, "")),
            patch("mutadock.docking.np_docking.vina_split", split),
            patch("mutadock.docking.np_docking.add_score_to_csv", add_csv),
            patch("mutadock.docking.np_docking.backup", return_value=False),
        ):
            np_docking.np_docking()
        return split, add_csv

    def _completed_text(self):
        return (
            Path(self.completed).read_text() if Path(self.completed).is_file() else ""
        )

    def test_baseline_both_pairs_complete(self):
        split, add_csv = self._run()
        self.assertEqual(split.call_count, 2)
        self.assertEqual(add_csv.call_count, 2)
        self.assertIn("receptorA.pdb", self._completed_text())
        self.assertIn("receptorB.pdb", self._completed_text())

    def test_vina_split_failure_does_not_abort_the_batch(self):
        """A pose file with no parseable VINA RESULT used to escape the loop."""
        from mutadock.docking.exceptions import DockingError

        split = MagicMock(
            side_effect=[DockingError("no VINA RESULT line"), (-8.5, "out.sdf")]
        )
        split, add_csv = self._run(split=split)
        # The second pair still ran.
        self.assertEqual(split.call_count, 2)
        self.assertEqual(add_csv.call_count, 1)

    def test_vina_split_failure_pair_is_not_marked_complete(self):
        from mutadock.docking.exceptions import DockingError

        split = MagicMock(
            side_effect=[DockingError("no VINA RESULT line"), (-8.5, "out.sdf")]
        )
        self._run(split=split)
        text = self._completed_text()
        self.assertNotIn("receptorA.pdb", text)
        self.assertIn("receptorB.pdb", text)

    def test_meeko_runtime_error_in_split_also_continues(self):
        split = MagicMock(
            side_effect=[RuntimeError("meeko conversion failed"), (-8.5, "out.sdf")]
        )
        split, add_csv = self._run(split=split)
        self.assertEqual(split.call_count, 2)
        self.assertEqual(add_csv.call_count, 1)

    def test_csv_write_failure_leaves_pair_unmarked(self):
        """Marking it complete would lose the affinity on the next resume."""
        from mutadock.docking.exceptions import DockingError

        add_csv = MagicMock(side_effect=[DockingError("disk full"), (True, "name")])
        self._run(add_csv=add_csv)
        text = self._completed_text()
        self.assertNotIn(
            "receptorA.pdb",
            text,
            "a pair whose score never reached the CSV was marked complete, so "
            "a resumed run would skip it and the affinity would be lost",
        )
        self.assertIn("receptorB.pdb", text)

    def test_csv_write_failure_does_not_abort_the_batch(self):
        from mutadock.docking.exceptions import DockingError

        add_csv = MagicMock(side_effect=[DockingError("disk full"), (True, "name")])
        _, add_csv = self._run(add_csv=add_csv)
        self.assertEqual(add_csv.call_count, 2)
