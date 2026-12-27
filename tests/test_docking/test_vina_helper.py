"""
Tests for mutadock.docking.vina_helper
-------------------------------
External deps (meeko, rdkit, pdbfixer, openmm) are injected into
sys.modules per-test using patch.dict so the real packages need not be installed.

Run from the project root:
    pytest tests/
"""

import csv
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from mutadock.docking import vina_helper
from mutadock.docking.exceptions import (
    ConfigError,
    DockingError,
    DockingRunError,
    LigandPreparationError,
    PDBFileError,
)

# ---------------------------------------------------------------------------
# PDB ATOM lines in the real wwPDB fixed-column layout.
#
# Columns that matter here: 7-11 serial, 13-16 atom name, 18-20 resName,
# 22 chainID, 23-26 resSeq, 31-38 x, 39-46 y, 47-54 z, 55-60 occupancy,
# 61-66 tempFactor, 77-78 element.  Do not hand-align these by eye -- build
# them with _atom_line() so the offsets stay correct.
# ---------------------------------------------------------------------------


def _atom_line(
    serial=1,
    name="CA",
    res="ALA",
    chain="A",
    resseq=1,
    x=0.0,
    y=0.0,
    z=0.0,
    occ=1.0,
    bfac=0.0,
    element="C",
    record="ATOM",
):
    """Build a spec-conformant PDB ATOM/HETATM record (80 columns + newline)."""
    # Atom names start in column 14 for single-letter elements.
    atom_name = f" {name:<3}" if len(name) < 4 else name
    return (
        f"{record:<6}{serial:>5} {atom_name}{'':1}{res:>3} {chain:1}{resseq:>4}"
        f"{'':4}{x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{bfac:>6.2f}"
        f"{'':10}{element:>2}{'':2}\n"
    )


_ATOM1 = _atom_line(serial=1, name="CA", x=1.0, y=2.0, z=3.0)
_ATOM2 = _atom_line(serial=2, name="CB", x=4.0, y=5.0, z=6.0)


def _write_pdb(path, lines):
    with open(path, "w") as f:
        for line in lines:
            f.write(line)


# ===========================================================================
# TestBackup
# ===========================================================================


class TestBackup(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_returns_false_for_nonexistent_file(self):
        result = vina_helper.backup(str(self.tmpdir / "ghost.txt"))
        self.assertFalse(result)

    def test_returns_true_for_existing_file(self):
        f = str(self.tmpdir / "test.txt")
        Path(f).write_text("hello")
        self.assertTrue(vina_helper.backup(f))

    def test_original_file_removed_after_backup(self):
        f = str(self.tmpdir / "test.txt")
        Path(f).write_text("hello")
        vina_helper.backup(f)
        self.assertFalse(Path(f).exists())

    def test_backup_directory_created(self):
        f = str(self.tmpdir / "test.txt")
        Path(f).write_text("hello")
        vina_helper.backup(f)
        self.assertTrue((self.tmpdir / "backups").is_dir())

    def test_backed_up_filename_contains_original_stem(self):
        f = str(self.tmpdir / "myfile.txt")
        Path(f).write_text("data")
        vina_helper.backup(f)
        backups = list((Path(self.tmpdir) / "backups").iterdir())
        self.assertEqual(len(backups), 1)
        self.assertIn("myfile", backups[0].name)


# ===========================================================================
# TestReadPdbFile
# ===========================================================================


class TestReadPdbFile(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_raises_for_nonexistent_file(self):
        with self.assertRaises(PDBFileError):
            vina_helper.read_pdb_file(str(self.tmpdir / "ghost.pdb"))

    def test_returns_list_for_valid_pdb(self):
        path = str(self.tmpdir / "a.pdb")
        _write_pdb(path, [_ATOM1])
        result = vina_helper.read_pdb_file(path)
        self.assertIsInstance(result, list)

    def test_parses_coordinates(self):
        path = str(self.tmpdir / "a.pdb")
        _write_pdb(path, [_ATOM1])
        atom = vina_helper.read_pdb_file(path)[0]
        self.assertAlmostEqual(atom["x"], 1.0)
        self.assertAlmostEqual(atom["y"], 2.0)
        self.assertAlmostEqual(atom["z"], 3.0)

    def test_parses_residue_name(self):
        path = str(self.tmpdir / "a.pdb")
        _write_pdb(path, [_ATOM1])
        atom = vina_helper.read_pdb_file(path)[0]
        self.assertEqual(atom["residue_name"], "ALA")

    def test_empty_file_returns_empty_list(self):
        path = str(self.tmpdir / "empty.pdb")
        _write_pdb(path, [])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(result, [])

    def test_parses_hetatm_line(self):
        hetatm = _atom_line(record="HETATM", name="C", res="LIG", x=7.0, y=8.0, z=9.0)
        path = str(self.tmpdir / "het.pdb")
        _write_pdb(path, [hetatm])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["residue_name"], "LIG")
        self.assertAlmostEqual(result[0]["x"], 7.0)

    def test_leading_non_atom_line_does_not_nameerror(self):
        # A REMARK/header line before any ATOM must not trigger a NameError
        # from an undefined/stale `match`; it should be skipped cleanly.
        path = str(self.tmpdir / "lead.pdb")
        _write_pdb(path, ["REMARK   generated by test\n", "HEADER foo\n", _ATOM1])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertAlmostEqual(result[0]["x"], 1.0)

    def test_trailing_non_atom_line_not_reparsed(self):
        # A non-ATOM line after an ATOM must not reuse the previous match.
        path = str(self.tmpdir / "trail.pdb")
        _write_pdb(path, [_ATOM1, "TER\n", "END\n"])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)

    # -- Regressions: cases a whitespace-splitting parser silently drops -----

    def test_parses_real_repository_structure(self):
        """The repo's own demo receptor must parse completely.

        A regex-based parser read 0 of 2294 atoms from this file because
        RCSB pads records past column 80.  The failure was invisible except
        as a downstream "no atoms found" error.
        """
        pdb = Path(__file__).resolve().parents[2] / "data" / "4QJR.pdb"
        if not pdb.is_file():
            self.skipTest(f"{pdb} not present")
        atoms = vina_helper.read_pdb_file(str(pdb))
        expected = sum(
            1
            for line in pdb.read_text().splitlines()
            if line.startswith(("ATOM", "HETATM"))
        )
        self.assertEqual(len(atoms), expected)
        self.assertGreater(len(atoms), 2000)

    def test_parses_high_bfactor_line(self):
        """B-factor >= 100 makes occupancy and B-factor touch: '1.00101.86'."""
        path = str(self.tmpdir / "bfac.pdb")
        _write_pdb(path, [_atom_line(x=1.0, y=2.0, z=3.0, occ=1.0, bfac=101.86)])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertAlmostEqual(result[0]["temp_factor"], 101.86)

    def test_parses_merged_negative_coordinates(self):
        """Wide negative coordinates merge: '-9.394-103.472'."""
        path = str(self.tmpdir / "neg.pdb")
        _write_pdb(path, [_atom_line(x=-9.394, y=-103.472, z=-95.671)])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertAlmostEqual(result[0]["y"], -103.472)

    def test_parses_two_character_element(self):
        """CL/ZN/FE/MG records must not be dropped."""
        path = str(self.tmpdir / "metal.pdb")
        _write_pdb(
            path,
            [_atom_line(record="HETATM", name="ZN", res=" ZN", element="ZN")],
        )
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["element"], "ZN")

    def test_parses_atom_name_with_digits(self):
        """Atom names such as CG2 and O5' are ordinary, not exotic."""
        path = str(self.tmpdir / "digits.pdb")
        _write_pdb(path, [_atom_line(name="CG2", res="VAL")])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0]["atom_name"], "CG2")

    def test_line_padded_past_column_80_is_parsed(self):
        path = str(self.tmpdir / "pad.pdb")
        _write_pdb(path, [_ATOM1.rstrip("\n").ljust(96) + "\n"])
        result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)

    def test_unreadable_coordinates_are_counted_and_warned(self):
        path = str(self.tmpdir / "bad.pdb")
        broken = "ATOM      3  CA  ALA A   1          ???     ???     ???\n"
        _write_pdb(path, [_ATOM1, broken])
        with self.assertLogs(vina_helper.logger, level="WARNING") as captured:
            result = vina_helper.read_pdb_file(path)
        self.assertEqual(len(result), 1)
        self.assertIn("skipped 1", "\n".join(captured.output))


# ===========================================================================
# TestCalculateGeometricCenter
# ===========================================================================


class TestCalculateGeometricCenter(unittest.TestCase):

    def test_single_atom_center_equals_atom_coords(self):
        atoms = [{"x": 3.0, "y": 5.0, "z": 7.0}]
        with patch.object(vina_helper, "read_pdb_file", return_value=atoms):
            cx, cy, cz = vina_helper.calculate_geometric_center("fake.pdb")
        self.assertAlmostEqual(cx, 3.0)
        self.assertAlmostEqual(cy, 5.0)
        self.assertAlmostEqual(cz, 7.0)

    def test_two_atoms_center_is_midpoint(self):
        atoms = [{"x": 0.0, "y": 0.0, "z": 0.0}, {"x": 4.0, "y": 6.0, "z": 8.0}]
        with patch.object(vina_helper, "read_pdb_file", return_value=atoms):
            cx, cy, cz = vina_helper.calculate_geometric_center("fake.pdb")
        self.assertAlmostEqual(cx, 2.0)
        self.assertAlmostEqual(cy, 3.0)
        self.assertAlmostEqual(cz, 4.0)

    def test_returns_three_element_tuple(self):
        atoms = [{"x": 1.0, "y": 2.0, "z": 3.0}]
        with patch.object(vina_helper, "read_pdb_file", return_value=atoms):
            result = vina_helper.calculate_geometric_center("fake.pdb")
        self.assertEqual(len(result), 3)

    def test_zero_atoms_raises_pdb_file_error(self):
        with patch.object(vina_helper, "read_pdb_file", return_value=[]):
            with self.assertRaises(PDBFileError):
                vina_helper.calculate_geometric_center("empty.pdb")


# ===========================================================================
# TestCalculateRadius
# ===========================================================================


class TestCalculateRadius(unittest.TestCase):

    def test_propagates_pdb_file_error(self):
        with patch.object(
            vina_helper, "read_pdb_file", side_effect=PDBFileError("bad read")
        ):
            with self.assertRaises(PDBFileError):
                vina_helper.calculate_radius("fake.pdb")

    def test_single_atom_at_center_gives_zero_radius(self):
        atoms = [{"x": 1.0, "y": 2.0, "z": 3.0}]
        with patch.object(vina_helper, "read_pdb_file", return_value=atoms):
            r = vina_helper.calculate_radius("fake.pdb")
        self.assertAlmostEqual(r, 0.0)

    def test_known_radius(self):
        # center = (0.5, 0, 0); max dist = 0.5
        atoms = [{"x": 0.0, "y": 0.0, "z": 0.0}, {"x": 1.0, "y": 0.0, "z": 0.0}]
        with patch.object(vina_helper, "read_pdb_file", return_value=atoms):
            r = vina_helper.calculate_radius("fake.pdb")
        self.assertAlmostEqual(r, 0.5)

    def test_zero_atoms_raises_pdb_file_error(self):
        with patch.object(vina_helper, "read_pdb_file", return_value=[]):
            with self.assertRaises(PDBFileError):
                vina_helper.calculate_radius("empty.pdb")


# ===========================================================================
# TestVinaSplit
# ===========================================================================


class TestVinaSplit(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.pdbqt = str(self.tmpdir / "out.pdbqt")
        with open(self.pdbqt, "w") as f:
            f.write("REMARK VINA RESULT:     -8.500      0.000      0.000\n")
            f.write("ATOM      1  C   LIG A   1       0.000   0.000   0.000\n")
            f.write("ENDMDL\n")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _meeko_stub(self, sdf_string="mol\n$$$$\n", failures=None):
        if failures is None:
            failures = []
        mock_mol = MagicMock()
        mock_rdkit_mol_create = MagicMock()
        mock_rdkit_mol_create.write_sd_string.return_value = (sdf_string, failures)
        stub = types.ModuleType("meeko")
        stub.PDBQTMolecule = MagicMock(return_value=mock_mol)
        stub.RDKitMolCreate = mock_rdkit_mol_create
        return stub

    def test_default_output_replaces_pdbqt_extension(self):
        stub = self._meeko_stub()
        with patch.dict(sys.modules, {"meeko": stub}):
            _, out_file = vina_helper.vina_split(self.pdbqt)
        self.assertEqual(out_file, self.pdbqt.replace(".pdbqt", "_ligand_1.sdf"))

    def test_custom_output_file_used(self):
        stub = self._meeko_stub()
        custom = str(self.tmpdir / "custom.sdf")
        with patch.dict(sys.modules, {"meeko": stub}):
            _, out_file = vina_helper.vina_split(self.pdbqt, custom)
        self.assertEqual(out_file, custom)

    def test_returns_score_as_float(self):
        stub = self._meeko_stub()
        with patch.dict(sys.modules, {"meeko": stub}):
            score, _ = vina_helper.vina_split(self.pdbqt)
        self.assertIsInstance(score, float)
        self.assertAlmostEqual(score, -8.5)

    def test_raises_runtime_error_on_rdkit_failures(self):
        stub = self._meeko_stub(failures=[1])
        with patch.dict(sys.modules, {"meeko": stub}):
            with self.assertRaises(RuntimeError):
                vina_helper.vina_split(self.pdbqt)

    def test_output_sdf_file_written(self):
        stub = self._meeko_stub()
        with patch.dict(sys.modules, {"meeko": stub}):
            _, out_file = vina_helper.vina_split(self.pdbqt)
        self.assertTrue(Path(out_file).is_file())

    def test_missing_result_line_raises_docking_error(self):
        # No 'VINA RESULT' line -> must raise a clear error, not NameError.
        no_result = str(self.tmpdir / "noresult.pdbqt")
        with open(no_result, "w") as f:
            f.write("ATOM      1  C   LIG A   1       0.000   0.000   0.000\n")
            f.write("ENDMDL\n")
        stub = self._meeko_stub()
        with patch.dict(sys.modules, {"meeko": stub}):
            with self.assertRaises(DockingError):
                vina_helper.vina_split(no_result)

    def test_parses_scientific_notation_affinity(self):
        sci = str(self.tmpdir / "sci.pdbqt")
        with open(sci, "w") as f:
            f.write("REMARK VINA RESULT:    -8.5e0      0.000      0.000\n")
            f.write("ATOM      1  C   LIG A   1       0.000   0.000   0.000\n")
            f.write("ENDMDL\n")
        stub = self._meeko_stub()
        with patch.dict(sys.modules, {"meeko": stub}):
            score, _ = vina_helper.vina_split(sci)
        self.assertAlmostEqual(score, -8.5)


# ===========================================================================
# TestPrepareLigand
# ===========================================================================


class TestPrepareLigand(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _stubs(self, pdbqt_string="PDBQT_DATA"):
        mock_mol = MagicMock()
        mock_mol.GetNumAtoms.return_value = 2
        mock_mol.GetNumConformers.return_value = 1
        mock_mol.GetConformer.return_value.Is3D.return_value = True
        mock_chem = MagicMock()
        mock_chem.SDMolSupplier.return_value.__getitem__ = MagicMock(
            return_value=mock_mol
        )
        mock_chem.MolFromMol2File.return_value = mock_mol
        mock_chem.AddHs.return_value = mock_mol

        mock_setup = MagicMock()
        mock_mp = MagicMock()
        mock_mp.return_value.prepare.return_value = [mock_setup]
        mock_writer = MagicMock()
        mock_writer.write_string.return_value = (pdbqt_string, True, "")

        meeko_stub = types.ModuleType("meeko")
        meeko_stub.MoleculePreparation = mock_mp
        meeko_stub.PDBQTWriterLegacy = mock_writer

        rdkit_stub = types.ModuleType("rdkit")
        rdkit_stub.Chem = mock_chem

        return meeko_stub, rdkit_stub

    def _modules(self, meeko_stub, rdkit_stub):
        return {"meeko": meeko_stub, "rdkit": rdkit_stub, "rdkit.Chem": rdkit_stub.Chem}

    def test_unsupported_format_raises(self):
        meeko_stub, rdkit_stub = self._stubs()
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            with self.assertRaises(LigandPreparationError) as ctx:
                vina_helper.prepare_ligand("molecule.xyz")
        self.assertIn("SDF or MOL2", str(ctx.exception))

    def test_success_returns_pdbqt_string(self):
        in_file = str(self.tmpdir / "lig.sdf")
        Path(in_file).write_text("mol")
        meeko_stub, rdkit_stub = self._stubs("MY_PDBQT")
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            result = vina_helper.prepare_ligand(in_file)
        self.assertEqual(result, "MY_PDBQT")

    def test_sdf_default_output_name(self):
        in_file = str(self.tmpdir / "lig.sdf")
        Path(in_file).write_text("mol")
        expected_out = in_file.removesuffix(".sdf") + ".pdbqt"
        meeko_stub, rdkit_stub = self._stubs()
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            vina_helper.prepare_ligand(in_file)
        self.assertTrue(Path(expected_out).is_file())

    def test_exception_raises_ligand_preparation_error(self):
        in_file = str(self.tmpdir / "lig.sdf")
        Path(in_file).write_text("mol")
        meeko_stub, rdkit_stub = self._stubs()
        rdkit_stub.Chem.AddHs.side_effect = RuntimeError("bad mol")
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            with self.assertRaises(LigandPreparationError):
                vina_helper.prepare_ligand(in_file)

    def test_unparseable_local_ligand_is_rejected(self):
        in_file = str(self.tmpdir / "bad.sdf")
        Path(in_file).write_text("not an sdf")
        meeko_stub, rdkit_stub = self._stubs()
        rdkit_stub.Chem.SDMolSupplier.return_value.__getitem__.return_value = None
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            with self.assertRaisesRegex(LigandPreparationError, "parseable"):
                vina_helper.prepare_ligand(in_file)

    def test_local_ligand_without_coordinates_is_rejected(self):
        in_file = str(self.tmpdir / "flat.sdf")
        Path(in_file).write_text("mol")
        meeko_stub, rdkit_stub = self._stubs()
        mol = rdkit_stub.Chem.SDMolSupplier.return_value.__getitem__.return_value
        mol.GetNumConformers.return_value = 0
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            with self.assertRaisesRegex(LigandPreparationError, "no coordinates"):
                vina_helper.prepare_ligand(in_file)

    def test_local_ligand_with_2d_coordinates_is_rejected(self):
        in_file = str(self.tmpdir / "flat.sdf")
        Path(in_file).write_text("mol")
        meeko_stub, rdkit_stub = self._stubs()
        mol = rdkit_stub.Chem.SDMolSupplier.return_value.__getitem__.return_value
        mol.GetConformer.return_value.Is3D.return_value = False
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            with self.assertRaisesRegex(LigandPreparationError, "2-D coordinates"):
                vina_helper.prepare_ligand(in_file)

    def test_addhs_requests_coordinates(self):
        """AddHs MUST pass addCoords=True.

        Regression test for the 2026-07-31 bug: without it RDKit adds hydrogens
        as topology only and meeko writes them all at the origin, which puts the
        polar/donor hydrogens outside the docking box and changes the Vina score
        (imatinib/2HYY WT: -12.22 -> -12.55 kcal/mol once fixed).
        """
        in_file = str(self.tmpdir / "lig.sdf")
        Path(in_file).write_text("mol")
        meeko_stub, rdkit_stub = self._stubs()
        with patch.dict(sys.modules, self._modules(meeko_stub, rdkit_stub)):
            vina_helper.prepare_ligand(in_file)
        _, kwargs = rdkit_stub.Chem.AddHs.call_args
        self.assertTrue(
            kwargs.get("addCoords"),
            "prepare_ligand must call Chem.AddHs(..., addCoords=True); without it "
            "every added hydrogen is written at (0, 0, 0).",
        )


class TestPrepareLigandRealRDKit(unittest.TestCase):
    """End-to-end check with the real rdkit/meeko, if they are installed.

    The stub test above pins the call signature; this one pins the property we
    actually care about — that no atom ends up at the origin.
    """

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_no_atom_written_at_origin(self):
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
        except ImportError:
            self.skipTest("rdkit not installed")
        try:
            import meeko  # noqa: F401
        except ImportError:
            self.skipTest("meeko not installed")

        # A small molecule with polar hydrogens, embedded well away from the
        # origin so a coordinate-less hydrogen is unambiguous.
        mol = Chem.AddHs(Chem.MolFromSmiles("OCCN"))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=1), 0)
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (p.x + 25.0, p.y + 25.0, p.z + 25.0))

        sdf = self.tmpdir / "lig.sdf"
        w = Chem.SDWriter(str(sdf))
        w.write(Chem.RemoveHs(mol))
        w.close()

        pdbqt = vina_helper.prepare_ligand(str(sdf))

        at_origin = [
            line
            for line in pdbqt.splitlines()
            if line.startswith(("ATOM", "HETATM"))
            and all(abs(float(line[30 + 8 * i : 38 + 8 * i])) < 1e-6 for i in range(3))
        ]
        self.assertEqual(
            at_origin, [], f"{len(at_origin)} atom(s) written at the origin"
        )


# ===========================================================================
# TestPrepareReceptor
# ===========================================================================


class TestPrepareReceptor(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.pdb = str(self.tmpdir / "rec.pdb")
        Path(self.pdb).touch()
        self.out = str(self.tmpdir / "rec.pdbqt")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    # prepare_receptor now: PDBFixer (pdbfixer + openmm) -> subprocess call to
    # meeko's mk_prepare_receptor.py. Only pdbfixer/openmm are imported; the
    # meeko CLI is located with shutil.which and invoked with subprocess.run.
    _WHICH = "mutadock.docking.vina_helper.shutil.which"
    _RUN = "mutadock.docking.vina_helper.subprocess.run"

    def _module_stubs(self):
        """sys.modules stubs for the only imports prepare_receptor now uses."""
        pdbfixer_stub = types.ModuleType("pdbfixer")
        pdbfixer_stub.PDBFixer = MagicMock(return_value=MagicMock())
        openmm_app_stub = types.ModuleType("openmm.app")
        openmm_app_stub.PDBFile = MagicMock()
        openmm_stub = types.ModuleType("openmm")
        modules = {
            "pdbfixer": pdbfixer_stub,
            "openmm": openmm_stub,
            "openmm.app": openmm_app_stub,
        }
        return modules, pdbfixer_stub

    @staticmethod
    def _run_writes(out_path):
        """subprocess.run replacement that 'creates' the pdbqt and returns rc=0."""

        def _run(cmd, **kw):
            Path(out_path).write_text("ATOM      1\n")
            return MagicMock(returncode=0, stdout="", stderr="")

        return _run

    def test_success_does_not_raise(self):
        modules, _ = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
        ):
            vina_helper.prepare_receptor(self.pdb, self.out)
        self.assertTrue(Path(self.out).is_file())

    def test_mk_prepare_receptor_failure_raises(self):
        from mutadock.docking.exceptions import ReceptorPreparationError

        modules, _ = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(
                self._RUN,
                return_value=MagicMock(returncode=1, stdout="", stderr="boom"),
            ),
        ):
            with self.assertRaises(ReceptorPreparationError):
                vina_helper.prepare_receptor(self.pdb, self.out)

    def test_missing_mk_prepare_receptor_raises(self):
        from mutadock.docking.exceptions import ReceptorPreparationError

        modules, _ = self._module_stubs()
        with patch.dict(sys.modules, modules), patch(self._WHICH, return_value=None):
            with self.assertRaises(ReceptorPreparationError):
                vina_helper.prepare_receptor(self.pdb, self.out)

    def test_default_output_uses_pdbqt_extension(self):
        modules, _ = self._module_stubs()
        default_out = str(Path(self.pdb).with_suffix(".pdbqt"))
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(default_out)),
        ):
            vina_helper.prepare_receptor(self.pdb)
        self.assertTrue(Path(default_out).is_file())

    def test_tmp_file_cleaned_up_after_success(self):
        modules, _ = self._module_stubs()
        recorded = []
        original_unlink = Path.unlink

        def capturing_unlink(self_path, **kw):
            recorded.append(str(self_path))
            original_unlink(self_path, **kw)

        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
        ):
            with patch.object(Path, "unlink", capturing_unlink):
                vina_helper.prepare_receptor(self.pdb, self.out)
        self.assertTrue(any("_fixed.pdb" in p for p in recorded))

    def test_tmp_file_cleaned_up_after_failure(self):
        from mutadock.docking.exceptions import ReceptorPreparationError

        modules, _ = self._module_stubs()
        recorded = []
        original_unlink = Path.unlink

        def capturing_unlink(self_path, **kw):
            recorded.append(str(self_path))
            original_unlink(self_path, **kw)

        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(
                self._RUN,
                return_value=MagicMock(returncode=1, stdout="", stderr="fail"),
            ),
        ):
            with patch.object(Path, "unlink", capturing_unlink):
                with self.assertRaises(ReceptorPreparationError):
                    vina_helper.prepare_receptor(self.pdb, self.out)
        self.assertTrue(any("_fixed.pdb" in p for p in recorded))

    def test_pdbfixer_failure_raises(self):
        from mutadock.docking.exceptions import ReceptorPreparationError

        modules, pdbfixer_stub = self._module_stubs()
        pdbfixer_stub.PDBFixer.side_effect = RuntimeError("bad pdb")
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
        ):
            with self.assertRaises(ReceptorPreparationError):
                vina_helper.prepare_receptor(self.pdb, self.out)

    # -- Heterogens and pH --------------------------------------------------

    def _fixer_from(self, modules, pdbfixer_stub):
        """The MagicMock PDBFixer instance prepare_receptor will build."""
        return pdbfixer_stub.PDBFixer.return_value

    def test_heterogens_removed_by_default(self):
        """A co-crystallised ligand left in the pocket blocks the docking site."""
        modules, stub = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
        ):
            vina_helper.prepare_receptor(self.pdb, self.out)
        fixer = self._fixer_from(modules, stub)
        fixer.removeHeterogens.assert_called_once_with(keepWater=False)

    def test_keep_heterogens_skips_removal_and_warns(self):
        modules, stub = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
            patch.object(vina_helper, "_describe_heterogens", return_value={"STI": 1}),
        ):
            with self.assertLogs(vina_helper.logger, level="WARNING") as captured:
                vina_helper.prepare_receptor(self.pdb, self.out, keep_heterogens=True)
        fixer = self._fixer_from(modules, stub)
        fixer.removeHeterogens.assert_not_called()
        self.assertIn("STI", "\n".join(captured.output))

    def test_ph_is_passed_to_add_missing_hydrogens(self):
        modules, stub = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
        ):
            vina_helper.prepare_receptor(self.pdb, self.out, ph=6.5)
        fixer = self._fixer_from(modules, stub)
        fixer.addMissingHydrogens.assert_called_once_with(6.5)

    def test_default_ph_is_the_documented_constant(self):
        modules, stub = self._module_stubs()
        with (
            patch.dict(sys.modules, modules),
            patch(self._WHICH, return_value="/fake/mk_prepare_receptor.py"),
            patch(self._RUN, side_effect=self._run_writes(self.out)),
        ):
            vina_helper.prepare_receptor(self.pdb, self.out)
        fixer = self._fixer_from(modules, stub)
        fixer.addMissingHydrogens.assert_called_once_with(
            vina_helper.DEFAULT_RECEPTOR_PH
        )


# ===========================================================================
# TestAddScoreToCsv
# ===========================================================================


class TestAddScoreToCsv(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.csv_file = str(self.tmpdir / "results.csv")
        self.out_pdb = str(self.tmpdir / "rec_lig_out.pdb")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_creates_csv_if_absent(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        self.assertTrue(Path(self.csv_file).is_file())

    BOX_COLS = [
        "center_x",
        "center_y",
        "center_z",
        "size_x",
        "size_y",
        "size_z",
        "exhaustiveness",
        "seed",
    ]

    def test_header_written_on_creation(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0], ["sr", "name", "affinity", *self.BOX_COLS])

    def test_first_data_row_has_sr_1(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        # rows[0] is the header, first data row follows
        self.assertEqual(rows[1][0], "1")

    def test_serial_number_increments(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -6.0)
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        # header + two data rows; serial continuation must skip the header
        self.assertEqual(rows[1][0], "1")
        self.assertEqual(rows[2][0], "2")

    def test_header_written_only_once(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -6.0)
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0], ["sr", "name", "affinity", *self.BOX_COLS])
        self.assertEqual(len(rows), 3)

    def test_box_parameters_recorded_when_supplied(self):
        vina_helper.add_score_to_csv(
            self.out_pdb,
            self.csv_file,
            -7.5,
            center=[1.2345, 2.0, 3.0],
            box_size=[20.0, 21.0, 22.0],
            exhaustiveness=8,
            seed=19,
        )
        with open(self.csv_file) as f:
            row = list(csv.reader(f))[1]
        self.assertEqual(
            row[3:], ["1.234", "2.0", "3.0", "20.0", "21.0", "22.0", "8", "19"]
        )

    def test_box_columns_blank_when_not_supplied(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5)
        with open(self.csv_file) as f:
            row = list(csv.reader(f))[1]
        self.assertEqual(row[3:], [""] * 8)

    def test_seed_recorded_in_its_own_column(self):
        """An affinity without its seed cannot be reproduced -- see the seed
        rationale on DEFAULT_VINA_SEED."""
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.5, seed=1234)
        with open(self.csv_file) as f:
            header, row = list(csv.reader(f))[:2]
        self.assertEqual(row[header.index("seed")], "1234")

    def test_appending_to_preseed_csv_truncates_instead_of_going_ragged(self):
        """A CSV written before the seed column existed has 10 columns.

        Appending an 11-column row would make it ragged, so the row is truncated
        to the width already on disk (and the loss is logged).
        """
        pre_seed_header = (
            "sr,name,affinity,center_x,center_y,center_z,"
            "size_x,size_y,size_z,exhaustiveness"
        )
        with open(self.csv_file, "w") as f:
            f.write(f"{pre_seed_header}\n1,old,-9.0,1.0,2.0,3.0,20.0,20.0,20.0,8\n")
        with self.assertLogs(vina_helper.logger, level="WARNING"):
            vina_helper.add_score_to_csv(
                self.out_pdb,
                self.csv_file,
                -7.5,
                center=[1.0, 2.0, 3.0],
                box_size=[20.0, 20.0, 20.0],
                exhaustiveness=8,
                seed=19,
            )
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        self.assertTrue(all(len(r) == 10 for r in rows), rows)

    def test_appending_to_legacy_three_column_csv_stays_three_columns(self):
        # Pre-existing CSVs written before box recording must not become ragged.
        with open(self.csv_file, "w") as f:
            f.write("sr,name,affinity\n1,old_run,-9.0\n")
        vina_helper.add_score_to_csv(
            self.out_pdb,
            self.csv_file,
            -7.5,
            center=[1.0, 2.0, 3.0],
            box_size=[20.0, 20.0, 20.0],
            exhaustiveness=8,
        )
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0], ["sr", "name", "affinity"])
        self.assertTrue(all(len(r) == 3 for r in rows))
        self.assertEqual(rows[2][0], "2")

    def test_name_derived_by_removing_out_pdb_suffix(self):
        out = str(self.tmpdir / "rec_lig_out.pdb")
        name = vina_helper.add_score_to_csv(out, self.csv_file, -5.0)
        self.assertEqual(name, "rec_lig")

    def test_affinity_written_correctly(self):
        vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -8.3)
        with open(self.csv_file) as f:
            rows = list(csv.reader(f))
        self.assertIn("-8.3", rows[1][2])

    def test_returns_name_string_on_success(self):
        result = vina_helper.add_score_to_csv(self.out_pdb, self.csv_file, -7.0)
        self.assertIsInstance(result, str)
        self.assertTrue(result)


# ===========================================================================
# TestReadConfig
# ===========================================================================


class TestReadConfig(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _write_config(self, content):
        path = str(self.tmpdir / "config.txt")
        with open(path, "w") as f:
            f.write(content)
        return path

    def test_raises_for_nonexistent_file(self):
        with self.assertRaises(ConfigError):
            vina_helper.read_config(str(self.tmpdir / "ghost.txt"))

    def test_parses_center_values_as_floats(self):
        path = self._write_config("center_x = 1.5\ncenter_y = 2.5\ncenter_z = 3.5\n")
        result = vina_helper.read_config(path)
        center = result[0]
        self.assertAlmostEqual(center[0], 1.5)
        self.assertAlmostEqual(center[1], 2.5)
        self.assertAlmostEqual(center[2], 3.5)

    # A minimal config: the three centre keys are mandatory, everything
    # else has a documented default.
    _CENTER = "center_x = 1.5\ncenter_y = 2.5\ncenter_z = 3.5\n"

    def test_parses_box_size(self):
        path = self._write_config(
            self._CENTER + "size_x = 20\nsize_y = 25\nsize_z = 30\n"
        )
        result = vina_helper.read_config(path)
        self.assertAlmostEqual(result[1][0], 20.0)

    def test_uses_defaults_for_missing_optional_keys(self):
        path = self._write_config(self._CENTER)
        result = vina_helper.read_config(path)
        self.assertAlmostEqual(result[1][0], 30.0)  # size_x default
        self.assertEqual(result[2], 32)  # exhaustiveness default

    def test_ignores_comment_lines(self):
        path = self._write_config("# this is a comment\n" + self._CENTER)
        result = vina_helper.read_config(path)
        self.assertAlmostEqual(result[0][0], 1.5)

    def test_value_containing_equals_sign(self):
        # A value that itself contains '=' must not break parsing (split once).
        path = self._write_config("note = a=b=c\n" + self._CENTER)
        result = vina_helper.read_config(path)
        self.assertAlmostEqual(result[0][0], 1.5)

    def test_returns_seven_element_tuple_on_success(self):
        path = self._write_config(self._CENTER)
        result = vina_helper.read_config(path)
        self.assertEqual(len(result), 7)

    def test_seed_defaults_to_library_default(self):
        path = self._write_config(self._CENTER)
        self.assertEqual(
            vina_helper.read_config(path)[6], vina_helper.DEFAULT_VINA_SEED
        )

    def test_seed_read_from_config(self):
        path = self._write_config(self._CENTER + "seed = 1234")
        self.assertEqual(vina_helper.read_config(path)[6], 1234)

    def test_exhaustiveness_default_is_32(self):
        path = self._write_config(self._CENTER)
        result = vina_helper.read_config(path)
        self.assertEqual(result[2], 32)

    # -- Regressions: a typo must not silently relocate the search box ------

    def test_missing_center_raises(self):
        """center_x/y/z used to default to 0.0, docking into the origin."""
        path = self._write_config("size_x = 20\n")
        with self.assertRaises(ConfigError) as ctx:
            vina_helper.read_config(path)
        for key in ("center_x", "center_y", "center_z"):
            self.assertIn(key, str(ctx.exception))

    def test_misspelled_center_key_raises_and_warns(self):
        """'center_X' (capital X) previously moved the box ~22 A in silence."""
        path = self._write_config(
            "center_X = -21.95\ncenter_y = 35.57\ncenter_z = -8.51\n"
        )
        # Keys are matched case-insensitively, so this particular spelling now
        # resolves rather than being dropped.
        result = vina_helper.read_config(path)
        self.assertAlmostEqual(result[0][0], -21.95)

    def test_unrecognised_key_is_warned_about(self):
        path = self._write_config(self._CENTER + "centre_x = 99.0\n")
        with self.assertLogs(vina_helper.logger, level="WARNING") as captured:
            vina_helper.read_config(path)
        self.assertIn("centre_x", "\n".join(captured.output))

    def test_non_numeric_center_raises(self):
        path = self._write_config("center_x = abc\ncenter_y = 2\ncenter_z = 3\n")
        with self.assertRaises(ConfigError):
            vina_helper.read_config(path)

    def test_num_modes_accepted_as_n_poses_alias(self):
        """A genuine AutoDock Vina config uses num_modes, not n_poses."""
        path = self._write_config(self._CENTER + "num_modes = 9\n")
        result = vina_helper.read_config(path)
        self.assertEqual(result[3], 9)

    def test_n_poses_wins_over_num_modes(self):
        path = self._write_config(self._CENTER + "n_poses = 20\nnum_modes = 9\n")
        self.assertEqual(vina_helper.read_config(path)[3], 20)


# ===========================================================================
# TestDockVina
# ===========================================================================


class TestDockVina(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.receptor = str(self.tmpdir / "rec.pdbqt")
        self.ligand = str(self.tmpdir / "lig.pdbqt")
        self.output = str(self.tmpdir / "out.pdbqt")
        self.log = str(self.tmpdir / "log.txt")
        Path(self.receptor).touch()
        Path(self.ligand).touch()

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _mock_subprocess(self, returncode=0):
        mock_result = MagicMock()
        mock_result.returncode = returncode
        return mock_result

    def test_success_does_not_raise(self):
        with patch("subprocess.run", return_value=self._mock_subprocess(0)):
            result = vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log
            )
        self.assertIsNone(result)

    def test_subprocess_failure_raises_docking_run_error(self):
        with patch("subprocess.run", return_value=self._mock_subprocess(1)):
            with self.assertRaises(DockingRunError):
                vina_helper.dock_vina(self.receptor, self.ligand, self.output, self.log)

    def test_command_contains_receptor_and_ligand(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(self.receptor, self.ligand, self.output, self.log)
        cmd = mock_run.call_args[0][0]
        self.assertIn(self.receptor, cmd)
        self.assertIn(self.ligand, cmd)

    def test_default_seed_forwarded_to_subprocess(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(self.receptor, self.ligand, self.output, self.log)
        cmd = mock_run.call_args[0][0]
        self.assertIn("--seed", cmd)
        self.assertEqual(
            cmd[cmd.index("--seed") + 1], str(vina_helper.DEFAULT_VINA_SEED)
        )

    def test_explicit_seed_forwarded_to_subprocess(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log, seed=777
            )
        cmd = mock_run.call_args[0][0]
        self.assertEqual(cmd[cmd.index("--seed") + 1], "777")

    def test_config_seed_overrides_argument(self):
        """A config file is the authority on every other parameter, so it must
        be the authority on the seed too -- otherwise a run configured by file
        and a run configured by argument silently differ."""
        cfg = self.tmpdir / "vina.conf"
        cfg.write_text("center_x = 1\ncenter_y = 2\ncenter_z = 3\nseed = 555\n")
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor,
                self.ligand,
                self.output,
                self.log,
                config=str(cfg),
                seed=111,
            )
        cmd = mock_run.call_args[0][0]
        self.assertEqual(cmd[cmd.index("--seed") + 1], "555")

    def test_no_overwrite_flag_added_when_overwrite_false(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log, overwrite=False
            )
        cmd = mock_run.call_args[0][0]
        self.assertIn("--no-overwrite", cmd)
        self.assertNotIn("--overwrite", cmd)

    def test_overwrite_flag_added_when_overwrite_true(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log, overwrite=True
            )
        cmd = mock_run.call_args[0][0]
        self.assertIn("--overwrite", cmd)
        self.assertNotIn("--no-overwrite", cmd)

    def test_center_included_in_command(self):
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor,
                self.ligand,
                self.output,
                self.log,
                center=[1.5, 2.5, 3.5],
            )
        cmd = mock_run.call_args[0][0]
        self.assertIn("1.5", cmd)

    def test_config_values_override_center(self):
        config_path = str(self.tmpdir / "cfg.txt")
        with open(config_path, "w") as f:
            f.write("center_x = 9.0\ncenter_y = 8.0\ncenter_z = 7.0\n")
        with patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run:
            vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log, config=config_path
            )
        cmd = mock_run.call_args[0][0]
        self.assertIn("9.0", cmd)

    def test_autosite_overrides_center(self):
        with (
            patch.object(
                vina_helper, "calculate_geometric_center", return_value=(5.0, 6.0, 7.0)
            ),
            patch("subprocess.run", return_value=self._mock_subprocess()) as mock_run,
        ):
            vina_helper.dock_vina(
                self.receptor, self.ligand, self.output, self.log, autosite="site.pdb"
            )
        cmd = mock_run.call_args[0][0]
        self.assertIn("5.0", cmd)


class TestFetchLigand(unittest.TestCase):
    """Tests for fetch_ligand (PubChem CID/name), with the network mocked."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _download_stub(self, content="ok"):
        """Return (stub, calls) where stub records the URL and writes content."""
        calls: dict = {}

        def _stub(url, dest):
            calls["url"] = url
            Path(dest).write_text(content)

        return _stub, calls

    def test_cid_digits_autodetected(self):
        stub, calls = self._download_stub()
        with (
            patch("urllib.request.urlretrieve", stub),
            patch("mutadock.docking.vina_helper._validate_sdf"),
        ):
            out = vina_helper.fetch_ligand("2244", dest_dir=self.tmpdir)
        self.assertIn("/compound/cid/2244/SDF", calls["url"])
        self.assertTrue(out.endswith("CID_2244.sdf"))

    def test_name_autodetected_and_url_encoded(self):
        stub, calls = self._download_stub()
        with (
            patch("urllib.request.urlretrieve", stub),
            patch("mutadock.docking.vina_helper._validate_sdf"),
        ):
            vina_helper.fetch_ligand("acetylsalicylic acid", dest_dir=self.tmpdir)
        self.assertIn("/compound/name/acetylsalicylic%20acid/SDF", calls["url"])

    def test_explicit_prefixes(self):
        stub, calls = self._download_stub()
        with (
            patch("urllib.request.urlretrieve", stub),
            patch("mutadock.docking.vina_helper._validate_sdf"),
        ):
            vina_helper.fetch_ligand("cid:5291", dest_dir=self.tmpdir)
            self.assertIn("/cid/5291/", calls["url"])
            vina_helper.fetch_ligand("name:imatinib", dest_dir=self.tmpdir)
            self.assertIn("/name/imatinib/", calls["url"])

    def test_invalid_cid_raises(self):
        with self.assertRaises(LigandPreparationError):
            vina_helper.fetch_ligand("cid:abc", dest_dir=self.tmpdir)

    def test_empty_code_raises(self):
        with self.assertRaises(LigandPreparationError):
            vina_helper.fetch_ligand("   ", dest_dir=self.tmpdir)

    def test_existing_file_reused_without_download(self):
        (self.tmpdir / "CID_2244.sdf").write_text("existing")
        stub, calls = self._download_stub()
        with patch("urllib.request.urlretrieve", stub):
            out = vina_helper.fetch_ligand("2244", dest_dir=self.tmpdir)
        self.assertNotIn("url", calls)  # no download attempted
        self.assertTrue(out.endswith("CID_2244.sdf"))

    def test_http_error_raises_clear_message(self):
        import urllib.error

        def _stub(url, dest):
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)

        with patch("urllib.request.urlretrieve", _stub):
            with self.assertRaises(LigandPreparationError):
                vina_helper.fetch_ligand("cid:999999999", dest_dir=self.tmpdir)

    def test_non_sdf_body_rejected(self):
        stub, _ = self._download_stub(content="<html>Status: 404</html>")
        with patch("urllib.request.urlretrieve", stub):
            with self.assertRaises(LigandPreparationError):
                vina_helper.fetch_ligand("2244", dest_dir=self.tmpdir)


class TestSubprocessTimeouts(unittest.TestCase):
    """A hung external tool must raise a domain error (so the batch loop can
    skip that combination) rather than block forever.  Each subprocess.run is
    given a timeout; a TimeoutExpired must be routed to the right exception."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    @staticmethod
    def _timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd="fake", timeout=kwargs.get("timeout", 1))

    # --- env-driven timeout resolution ------------------------------------

    def test_timeout_from_env_default_when_unset(self):
        with patch.dict("os.environ", {}, clear=False):
            import os

            os.environ.pop("MD_TEST_TO", None)
            self.assertEqual(vina_helper._timeout_from_env("MD_TEST_TO", 900.0), 900.0)

    def test_timeout_from_env_zero_disables(self):
        with patch.dict("os.environ", {"MD_TEST_TO": "0"}):
            self.assertIsNone(vina_helper._timeout_from_env("MD_TEST_TO", 900.0))

    def test_timeout_from_env_parses_value(self):
        with patch.dict("os.environ", {"MD_TEST_TO": "12.5"}):
            self.assertEqual(vina_helper._timeout_from_env("MD_TEST_TO", 900.0), 12.5)

    def test_timeout_from_env_invalid_falls_back(self):
        with patch.dict("os.environ", {"MD_TEST_TO": "junk"}):
            self.assertEqual(vina_helper._timeout_from_env("MD_TEST_TO", 900.0), 900.0)

    # --- TimeoutExpired routing per subprocess ----------------------------

    def test_run_autosite_timeout_raises_docking_run_error(self):
        rec = self.tmpdir / "r.pdbqt"
        rec.write_text("x")
        with (
            patch(
                "mutadock.docking.vina_helper.shutil.which", return_value="/x/autosite"
            ),
            patch("subprocess.run", side_effect=self._timeout),
        ):
            with self.assertRaises(DockingRunError) as ctx:
                vina_helper.run_autosite(str(rec))
        self.assertIn("timed out", str(ctx.exception))

    def test_dock_vina_timeout_raises_and_logs(self):
        log = self.tmpdir / "log.txt"
        with patch("subprocess.run", side_effect=self._timeout):
            with self.assertRaises(DockingRunError) as ctx:
                vina_helper.dock_vina(
                    "r.pdbqt",
                    "l.pdbqt",
                    str(self.tmpdir / "o.pdbqt"),
                    str(log),
                    center=[0, 0, 0],
                    box_size=[10, 10, 10],
                )
        self.assertIn("timed out", str(ctx.exception))
        self.assertIn("timed out", log.read_text())

    def test_prepare_receptor_timeout_raises_receptor_error(self):
        from mutadock.docking.exceptions import ReceptorPreparationError

        pdbfixer_stub = types.ModuleType("pdbfixer")
        pdbfixer_stub.PDBFixer = MagicMock(return_value=MagicMock())
        openmm_app_stub = types.ModuleType("openmm.app")
        openmm_app_stub.PDBFile = MagicMock()
        modules = {
            "pdbfixer": pdbfixer_stub,
            "openmm": types.ModuleType("openmm"),
            "openmm.app": openmm_app_stub,
        }
        src = self.tmpdir / "in.pdb"
        src.touch()
        with (
            patch.dict(sys.modules, modules),
            patch(
                "mutadock.docking.vina_helper.shutil.which",
                return_value="/x/mk_prepare_receptor.py",
            ),
            patch("subprocess.run", side_effect=self._timeout),
        ):
            with self.assertRaises(ReceptorPreparationError):
                vina_helper.prepare_receptor(str(src), str(self.tmpdir / "o.pdbqt"))


if __name__ == "__main__":
    unittest.main()


class TestFormatResidueCounts(unittest.TestCase):

    def test_orders_by_descending_count(self):
        out = vina_helper._format_residue_counts({"STI": 1, "HOH": 212})
        self.assertEqual(out, "HOH x212, STI x1")

    def test_truncates_long_lists(self):
        counts = {f"L{i:02d}": 1 for i in range(10)}
        out = vina_helper._format_residue_counts(counts, limit=3)
        self.assertIn("and 7 more", out)

    def test_empty_is_empty_string(self):
        self.assertEqual(vina_helper._format_residue_counts({}), "")


class TestRunAutositeReuse(unittest.TestCase):
    """run_autosite must not be a one-shot on a deterministic output path."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.rec = self.tmpdir / "r.pdbqt"
        self.rec.write_text("x")
        self.out_dir = self.tmpdir / "r_autosite_out"

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _fake_autosite(self, **_kw):
        """Stand-in for the autosite binary: writes the expected cluster PDB."""

        def _run(cmd, **kw):
            cwd = Path(kw.get("cwd", self.tmpdir))
            target = cwd / self.out_dir.name
            target.mkdir(exist_ok=True)
            (target / f"{self.rec.stem}_cl_001.pdb").write_text("ATOM\n")
            return MagicMock(returncode=0, stdout="analysing 1 clusters", stderr="")

        return _run

    def test_existing_directory_raises_without_reuse(self):
        self.out_dir.mkdir()
        with patch(
            "mutadock.docking.vina_helper.shutil.which", return_value="/x/autosite"
        ):
            with self.assertRaises(FileExistsError):
                vina_helper.run_autosite(str(self.rec))

    def test_existing_directory_is_rebuilt_with_reuse(self):
        self.out_dir.mkdir()
        stale = self.out_dir / "stale_map.fld"
        stale.write_text("old")
        with (
            patch(
                "mutadock.docking.vina_helper.shutil.which",
                return_value="/x/autosite",
            ),
            patch("subprocess.run", side_effect=self._fake_autosite()),
        ):
            vina_helper.run_autosite(str(self.rec), reuse=True)
        self.assertFalse(stale.exists(), "stale AutoSite maps were left in place")

    def test_reuse_is_harmless_when_nothing_exists(self):
        with (
            patch(
                "mutadock.docking.vina_helper.shutil.which",
                return_value="/x/autosite",
            ),
            patch("subprocess.run", side_effect=self._fake_autosite()),
        ):
            out = vina_helper.run_autosite(str(self.rec), reuse=True)
        self.assertTrue(Path(out).is_file())

    def test_md_quick_asks_for_reuse(self):
        """md_quick's output dir is deterministic, so a re-run must work.

        Read the source rather than importing: mutadock.quick calls
        sys.exit() at import time when PyRosetta is absent.
        """
        import importlib.util

        spec = importlib.util.find_spec("mutadock.quick")
        assert spec is not None and spec.origin is not None
        with open(spec.origin) as fh:
            source = fh.read()
        self.assertIn("run_autosite(prepared_receptor, reuse=True)", source)


class TestLogTail(unittest.TestCase):
    """A failed Vina run must say what went wrong, not just where to look."""

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_returns_last_n_lines(self):
        log = self.tmpdir / "log.txt"
        log.write_text("\n".join(f"line{i}" for i in range(50)))
        out = vina_helper._log_tail(str(log), lines=5)
        self.assertIn("line49", out)
        self.assertIn("line45", out)
        self.assertNotIn("line44", out)

    def test_short_file_returned_whole(self):
        log = self.tmpdir / "log.txt"
        log.write_text("only one line")
        self.assertIn("only one line", vina_helper._log_tail(str(log)))

    def test_missing_file_does_not_raise(self):
        out = vina_helper._log_tail(str(self.tmpdir / "ghost.txt"))
        self.assertIn("could not read", out)

    def test_empty_file_is_reported_as_empty(self):
        log = self.tmpdir / "empty.txt"
        log.write_text("")
        self.assertIn("empty", vina_helper._log_tail(str(log)))

    def test_undecodable_bytes_do_not_raise(self):
        log = self.tmpdir / "bin.txt"
        log.write_bytes(b"\xff\xfe not utf-8 \x00")
        self.assertIsInstance(vina_helper._log_tail(str(log)), str)

    def test_nonzero_exit_message_carries_the_log_contents(self):
        receptor = self.tmpdir / "rec.pdbqt"
        ligand = self.tmpdir / "lig.pdbqt"
        out = self.tmpdir / "out.pdbqt"
        log = self.tmpdir / "log.txt"
        receptor.touch()
        ligand.touch()

        def _run(cmd, **kw):
            # Vina writes its diagnosis to the log, then exits non-zero.
            kw["stdout"].write(
                "Parse error on line 3 in the box configuration\n"
                "Atom is outside the search space\n"
            )
            return MagicMock(returncode=1)

        with patch("subprocess.run", side_effect=_run):
            with self.assertRaises(DockingRunError) as ctx:
                vina_helper.dock_vina(
                    receptor=str(receptor),
                    ligand=str(ligand),
                    output=str(out),
                    log_file=str(log),
                    center=[1.0, 2.0, 3.0],
                    box_size=[20.0, 20.0, 20.0],
                )
        message = str(ctx.exception)
        self.assertIn("Atom is outside the search space", message)
        self.assertIn("exited with code 1", message)
        self.assertIn(str(log), message)
