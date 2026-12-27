"""
Tests for same-residue combination filtering in the double/triple ΔΔG scans.
----------------------------------------------------------------------------
The single-mutation CSV holds up to 19 substitutions for one residue, and
``md_mutate`` feeds the top 100 rows by ΔΔG into the double scan -- so a hot
position reliably contributes several of them.  ``combinations()`` then pairs
a site with itself.

``predict_ddG.apply_mutations`` applies the chosen substitutions one at a
time, so for two rows at the same residue the second simply overwrites the
first: the structure that gets scored is a *single* mutant, but it is written
to the CSV as a double carrying two different ``prAA`` values, and
``generate_double_mutation`` then builds a PDB for a mutant that cannot exist.
The wild-type reference is equally wrong -- ``wt_reference_score(pose, [p, p])``
self-mutates one site twice.

PyRosetta is stubbed by conftest.py, so these tests check the *selection*
logic rather than any energy.

Run from the project root:
    pytest tests/test_mutation/test_ddg_same_site.py
"""

import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

from mutadock.mutation import ddg_calc_double, ddg_calc_triple

_SINGLE_FIELDS = ["sr", "pdb", "chain", "position", "wtAA", "prAA", "wtProb", "prProb"]


def _row(sr, chain, position, wt, pr):
    return {
        "sr": sr,
        "pdb": "test",
        "chain": chain,
        "position": position,
        "wtAA": wt,
        "prAA": pr,
        "wtProb": 0.02,
        "prProb": 0.01,
    }


def _write_csv(path, rows, fields=_SINGLE_FIELDS):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _summary(**kw):
    base = {
        "ddG_value": -1.0,
        "ddG_sd": 0.0,
        "ddG_kcal": -0.34,
        "n_replicates": 1,
    }
    base.update(kw)
    return base


class _PoseStubs:
    """Patches that let calc_*_ddg run without PyRosetta."""

    def __init__(self, module):
        self.module = module
        name = module.__name__

        mock_pose = MagicMock(name="pose")
        pdb_info = MagicMock()
        # Distinct pose numbers per (chain, position) so a same-site pair is
        # not accidentally masked by a constant stub.
        pdb_info.pdb2pose.side_effect = lambda chain, position: int(position)
        mock_pose.pdb_info.return_value = pdb_info

        self._patches = [
            patch(f"{name}.init"),
            patch(f"{name}.pose_from_pdb", return_value=mock_pose),
            patch(f"{name}.backup"),
            patch(f"{name}.in_directory"),
            patch("mutadock.mutation.predict_ddG.get_scorefxn", MagicMock()),
            # One scalar per replicate: the caller averages across replicates.
            patch(
                "mutadock.mutation.predict_ddG.wt_reference_score",
                return_value=0.0,
            ),
            patch(
                "mutadock.mutation.predict_ddG.apply_mutations",
                return_value=MagicMock(),
            ),
            patch(
                "mutadock.mutation.predict_ddG.summarize_ddg",
                return_value=_summary(),
            ),
            patch(
                "mutadock.mutation.predict_ddG.protocol_label",
                return_value="min",
            ),
        ]

    def __enter__(self):
        for p in self._patches:
            p.start()
        return self

    def __exit__(self, *exc):
        for p in reversed(self._patches):
            p.stop()
        return False


class TestDoubleSameSite(unittest.TestCase):

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.pdb = str(self.tmpdir / "wt.pdb")
        Path(self.pdb).touch()
        self.in_csv = str(self.tmpdir / "single.csv")
        self.out_csv = str(self.tmpdir / "double.csv")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def test_two_substitutions_at_one_residue_are_not_paired(self):
        """A386H + A386Q is not a double mutant; it is two rivals for one site."""
        _write_csv(
            self.in_csv,
            [
                _row(1, "A", 386, "ASN", "HIS"),
                _row(2, "A", 386, "ASN", "GLN"),
            ],
        )
        with _PoseStubs(ddg_calc_double):
            ddg_calc_double.calc_double_ddg(
                pdb_file=self.pdb, single_csv=self.in_csv, out_csv=self.out_csv
            )
        self.assertEqual(_read(self.out_csv), [])

    def test_distinct_residues_are_still_paired(self):
        _write_csv(
            self.in_csv,
            [
                _row(1, "A", 386, "ASN", "HIS"),
                _row(2, "A", 387, "HIS", "GLU"),
            ],
        )
        with _PoseStubs(ddg_calc_double):
            ddg_calc_double.calc_double_ddg(
                pdb_file=self.pdb, single_csv=self.in_csv, out_csv=self.out_csv
            )
        rows = _read(self.out_csv)
        self.assertEqual(len(rows), 1)
        self.assertNotEqual(
            (rows[0]["chain1"], rows[0]["mut1_position"]),
            (rows[0]["chain2"], rows[0]["mut2_position"]),
        )

    def test_same_position_on_different_chains_is_a_real_double(self):
        """Position alone is not identity -- chain A 386 and chain B 386 differ."""
        _write_csv(
            self.in_csv,
            [
                _row(1, "A", 386, "ASN", "HIS"),
                _row(2, "B", 386, "ASN", "GLN"),
            ],
        )
        with _PoseStubs(ddg_calc_double):
            ddg_calc_double.calc_double_ddg(
                pdb_file=self.pdb, single_csv=self.in_csv, out_csv=self.out_csv
            )
        self.assertEqual(len(_read(self.out_csv)), 1)

    def test_mixed_input_keeps_only_the_valid_pairs(self):
        """3 rows at 2 sites: C(3,2)=3 pairs, of which 1 is same-site."""
        _write_csv(
            self.in_csv,
            [
                _row(1, "A", 386, "ASN", "HIS"),
                _row(2, "A", 386, "ASN", "GLN"),
                _row(3, "A", 387, "HIS", "GLU"),
            ],
        )
        with _PoseStubs(ddg_calc_double):
            ddg_calc_double.calc_double_ddg(
                pdb_file=self.pdb, single_csv=self.in_csv, out_csv=self.out_csv
            )
        rows = _read(self.out_csv)
        self.assertEqual(len(rows), 2)
        for row in rows:
            self.assertNotEqual(row["mut1_position"], row["mut2_position"])


class TestTripleSameSite(unittest.TestCase):

    _DOUBLE_FIELDS = [
        "sr",
        "pdb",
        "combination",
        "mut1_wtAA",
        "chain1",
        "mut1_position",
        "mut1_prAA",
        "mut2_wtAA",
        "chain2",
        "mut2_position",
        "mut2_prAA",
        "double_ddG_value",
    ]

    def setUp(self):
        self.tmpdir = Path(tempfile.mkdtemp())
        self.pdb = str(self.tmpdir / "wt.pdb")
        Path(self.pdb).touch()
        self.in_csv = str(self.tmpdir / "double.csv")
        self.out_csv = str(self.tmpdir / "triple.csv")

    def tearDown(self):
        import shutil

        shutil.rmtree(self.tmpdir, ignore_errors=True)

    def _write_double(self, pairs):
        rows = []
        for i, ((c1, p1, w1, n1), (c2, p2, w2, n2)) in enumerate(pairs, start=1):
            rows.append(
                {
                    "sr": i,
                    "pdb": "test",
                    "combination": f"c{i}",
                    "mut1_wtAA": w1,
                    "chain1": c1,
                    "mut1_position": p1,
                    "mut1_prAA": n1,
                    "mut2_wtAA": w2,
                    "chain2": c2,
                    "mut2_position": p2,
                    "mut2_prAA": n2,
                    "double_ddG_value": -1.0,
                }
            )
        _write_csv(self.in_csv, rows, self._DOUBLE_FIELDS)

    def test_triple_touching_one_residue_twice_is_dropped(self):
        # Two pairs over three rows: 386H/387E and 386Q/388R.  The flattened
        # mutation list has 386 twice, so the C(4,3) triples that contain both
        # must be skipped and only the all-distinct ones kept.
        self._write_double(
            [
                (("A", 386, "ASN", "HIS"), ("A", 387, "HIS", "GLU")),
                (("A", 386, "ASN", "GLN"), ("A", 388, "ARG", "LYS")),
            ]
        )
        with _PoseStubs(ddg_calc_triple):
            ddg_calc_triple.calc_triple_ddg(
                pdb_file=self.pdb,
                double_csv=self.in_csv,
                out_csv=self.out_csv,
                total=-1,
            )
        rows = _read(self.out_csv)
        for row in rows:
            sites = {
                (row["chain1"], row["mut1_position"]),
                (row["chain2"], row["mut2_position"]),
                (row["chain3"], row["mut3_position"]),
            }
            self.assertEqual(len(sites), 3, f"triple repeats a residue: {sites}")

    def test_three_distinct_residues_are_kept(self):
        self._write_double(
            [
                (("A", 386, "ASN", "HIS"), ("A", 387, "HIS", "GLU")),
                (("A", 388, "ARG", "LYS"), ("A", 389, "SER", "ALA")),
            ]
        )
        with _PoseStubs(ddg_calc_triple):
            ddg_calc_triple.calc_triple_ddg(
                pdb_file=self.pdb,
                double_csv=self.in_csv,
                out_csv=self.out_csv,
                total=-1,
            )
        self.assertGreater(len(_read(self.out_csv)), 0)


if __name__ == "__main__":
    unittest.main()
