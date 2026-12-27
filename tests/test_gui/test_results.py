"""Typed run summaries, section statuses and CSV paging."""

from __future__ import annotations

from pathlib import Path

import pytest

from mutadock.gui.results import (
    MAX_PAGE,
    SECTIONS,
    classify_file,
    read_csv_page,
    run_summary,
)

DEMO = Path("/mnt/c/N Drive/16. Mutadock/demo")

SINGLE_HEADER = "sr,pdb,chain,position,wtAA,prAA,wtProb,prProb,ddG_value"
DOCK_HEADER = (
    "sr,name,affinity,center_x,center_y,center_z,"
    "size_x,size_y,size_z,exhaustiveness,seed"
)


def write(path: Path, *lines: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def run(tmp_path: Path) -> Path:
    d = tmp_path / "run"
    write(
        d / "prot_ddG_sorted.csv",
        SINGLE_HEADER + ",ddG_sd,ddG_kcal,n_replicates,ddG_protocol",
        "1,prot,A,386,ASN,HIS,0.02,0.02,-26.5,0.4,-9.01,3,cartesian",
        "2,prot,A,221,PRO,SER,0.05,0.01,-3.5,0.2,-1.19,3,cartesian",
        "3,prot,A,100,GLY,TRP,0.05,0.01,12.0,0.9,4.08,3,cartesian",
    )
    write(
        d / "prot_ddG.csv",
        SINGLE_HEADER,
        "1,prot,A,386,ASN,HIS,0.02,0.02,-26.5",
        "2,prot,A,221,PRO,SER,0.05,0.01,-3.5",
        "3,prot,A,100,GLY,TRP,0.05,0.01,12.0",
    )
    write(
        d / "docking_results.csv",
        DOCK_HEADER,
        "1,mut_a_Ligand,-7.4,1,2,3,20,20,20,8,19",
        "2,mut_b_Ligand,-5.1,1,2,3,20,20,20,8,19",
    )
    write(
        d / "prot_mutations.csv",
        "sr,pdb,chain,position,wtAA,prAA,wtProb,prProb",
        "1,prot,A,386,ASN,HIS,0.02,0.02",
    )
    return d


# ------------------------------------------------------------------- sections
def test_sections_are_typed_and_separate(run):
    s = run_summary(run)
    keys = [sec["key"] for sec in s["sections"]]
    assert keys == list(SECTIONS)
    by = {sec["key"]: sec for sec in s["sections"]}
    assert by["single"]["status"] == "valid"
    assert by["docking"]["status"] == "valid"
    assert by["double"]["status"] == "missing"
    assert by["triple"]["status"] == "missing"
    # Each section keeps its own columns and units.
    assert "ddG_value" in by["single"]["columns"]
    assert "affinity" in by["docking"]["columns"]
    assert "not kcal/mol" in by["single"]["units"]
    assert "kcal/mol" in by["docking"]["units"]
    assert s["is_run"]


def test_sorted_file_is_preferred_over_checkpoint(run):
    single = next(s for s in run_summary(run)["sections"] if s["key"] == "single")
    assert Path(single["file"]).name == "prot_ddG_sorted.csv"
    assert len(single["files"]) == 2


def test_preview_is_best_first(run):
    single = next(s for s in run_summary(run)["sections"] if s["key"] == "single")
    assert [r["ddG_value"] for r in single["preview"]] == ["-26.5", "-3.5", "12.0"]
    assert single["metadata"]["best"] == -26.5
    assert single["metadata"]["n_stabilizing"] == 2


def test_scientific_metadata_is_surfaced(run):
    s = run_summary(run)
    by = {sec["key"]: sec for sec in s["sections"]}
    assert by["single"]["metadata"]["protocol"] == "cartesian"
    assert by["single"]["metadata"]["replicates"] == 3
    assert by["single"]["metadata"]["reu_to_kcal"] == pytest.approx(0.34, abs=0.005)
    assert by["single"]["metadata"]["has_sd"] is True
    assert by["docking"]["metadata"]["seed"] == "19"
    assert by["docking"]["metadata"]["box"]["size"] == [20.0, 20.0, 20.0]
    assert s["headline"]["best_ddg_kcal"] == pytest.approx(-9.01, abs=0.01)


def test_headline_never_invents_zeros(tmp_path):
    empty = tmp_path / "nothing"
    empty.mkdir()
    s = run_summary(empty)
    assert not s["is_run"]
    assert s["headline"]["best_ddg"] is None
    assert s["headline"]["best_affinity"] is None
    assert all(sec["status"] == "missing" for sec in s["sections"])


def test_missing_values_stay_none(tmp_path):
    d = tmp_path / "r"
    write(
        d / "x_ddG_sorted.csv",
        SINGLE_HEADER,
        "1,prot,A,386,ASN,HIS,,,-1.0",
        "2,prot,A,9,GLY,ALA,0.1,0.1,",
    )
    sec = next(s for s in run_summary(d)["sections"] if s["key"] == "single")
    assert sec["preview"][0]["wtProb"] is None
    # A row with no ΔΔG sinks below real values rather than counting as 0.
    assert sec["preview"][-1]["ddG_value"] is None
    assert sec["metadata"]["n_values"] == 1


# ------------------------------------------------------------------- statuses
def test_empty_file(tmp_path):
    d = tmp_path / "r"
    write(d / "x_ddG_sorted.csv", SINGLE_HEADER)
    sec = next(s for s in run_summary(d)["sections"] if s["key"] == "single")
    assert sec["status"] == "empty" and sec["rows"] == 0


def test_invalid_missing_column(tmp_path):
    d = tmp_path / "r"
    write(d / "x_ddG_sorted.csv", "sr,pdb,chain", "1,prot,A")
    sec = next(s for s in run_summary(d)["sections"] if s["key"] == "single")
    assert sec["status"] == "invalid"
    assert "ddG_value" in sec["missing_columns"] or "ddG_value" in sec["detail"]


def test_lone_checkpoint_is_valid_not_incomplete(tmp_path):
    """A standalone md_ddg_single run writes no *_sorted file — it is done."""
    d = tmp_path / "r"
    write(d / "x_ddG.csv", SINGLE_HEADER, "1,prot,A,1,GLY,ALA,0.1,0.1,-1.0")
    sec = next(s for s in run_summary(d)["sections"] if s["key"] == "single")
    assert sec["status"] == "valid"
    assert "no *_sorted copy" in sec["detail"]


def test_lone_checkpoint_is_incomplete_while_a_job_writes_there(tmp_path):
    d = tmp_path / "r"
    write(d / "x_ddG.csv", SINGLE_HEADER, "1,prot,A,1,GLY,ALA,0.1,0.1,-1.0")
    sec = next(
        s for s in run_summary(d, active=True)["sections"] if s["key"] == "single"
    )
    assert sec["status"] == "incomplete" and "still writing" in sec["detail"]


def test_incomplete_when_sorted_lags_checkpoint(tmp_path):
    d = tmp_path / "r"
    write(
        d / "x_ddG.csv",
        SINGLE_HEADER,
        "1,prot,A,1,GLY,ALA,0.1,0.1,-1.0",
        "2,prot,A,2,GLY,SER,0.1,0.1,-2.0",
    )
    write(d / "x_ddG_sorted.csv", SINGLE_HEADER, "1,prot,A,2,GLY,SER,0.1,0.1,-2.0")
    sec = next(s for s in run_summary(d)["sections"] if s["key"] == "single")
    assert sec["status"] == "incomplete" and "probably still going" in sec["detail"]
    assert "1 rows" in sec["detail"] and "already has 2" in sec["detail"]


def test_docking_and_mutations_need_no_sorted_companion(run):
    """md_dock / md_csv_generator never write *_sorted — not 'incomplete'."""
    by = {s["key"]: s for s in run_summary(run)["sections"]}
    assert by["docking"]["status"] == "valid"
    assert by["mutations"]["status"] == "valid"


def test_docking_incomplete_when_completed_txt_is_ahead(run):
    (run / "rec_lig_completed.txt").write_text(
        "\n".join(f"('r{i}.pdb', 'l.sdf')" for i in range(5)) + "\n"
    )
    sec = next(s for s in run_summary(run)["sections"] if s["key"] == "docking")
    assert sec["status"] == "incomplete"
    assert "5 receptor-ligand pairs" in sec["detail"]
    assert sec["metadata"]["completed_pairs"] == 5


def test_classify_unreadable(tmp_path):
    info = classify_file(tmp_path / "gone.csv", "single")
    assert info["status"] == "invalid"


# ------------------------------------------------------------------ artifacts
def test_artifacts(run):
    write(run / "reports" / "report.html", "<html></html>")
    (run / "reports" / "report.pptx").write_bytes(b"PK\x03\x04")
    (run / "reports" / "figures").mkdir()
    (run / "reports" / "figures" / "f1.png").write_bytes(b"\x89PNG")
    (run / "mutation_prot").mkdir()
    (run / "mutation_prot" / "1_ASN-A386-HIS.pdb").write_text("ATOM\n")
    (run / "mut_a_Ligand_out.sdf").write_text("x\n")
    (run / "mut_a_Ligand_log.txt").write_text("x\n")
    a = run_summary(run)["artifacts"]
    assert {r["name"] for r in a["reports"]} == {"report.html", "report.pptx"}
    assert [f["name"] for f in a["figures"]] == ["f1.png"]
    assert a["n_mutant_pdbs"] == 1 and len(a["poses"]) == 1 and len(a["logs"]) == 1


# ---------------------------------------------------------------- CSV paging
def test_paging(run):
    path = run / "prot_ddG_sorted.csv"
    page = read_csv_page(path, offset=1, limit=1)
    assert page["total"] == 3 and len(page["rows"]) == 1
    assert page["offset"] == 1 and page["rows"][0]["position"] == "221"


def test_limit_is_capped(run):
    page = read_csv_page(run / "prot_ddG_sorted.csv", limit=10**6)
    assert page["limit"] == MAX_PAGE


def test_numeric_sort_beats_lexicographic(run):
    page = read_csv_page(run / "prot_ddG_sorted.csv", sort="ddG_value")
    assert [r["ddG_value"] for r in page["rows"]] == ["-26.5", "-3.5", "12.0"]
    desc = read_csv_page(run / "prot_ddG_sorted.csv", sort="ddG_value", desc=True)
    assert [r["ddG_value"] for r in desc["rows"]] == ["12.0", "-3.5", "-26.5"]
    assert desc["sorted"] is True and desc["sort"] == "ddG_value"


def test_text_sort(run):
    page = read_csv_page(run / "prot_ddG_sorted.csv", sort="prAA")
    assert [r["prAA"] for r in page["rows"]] == ["HIS", "SER", "TRP"]


def test_sort_unknown_column(run):
    with pytest.raises(ValueError, match="No such column"):
        read_csv_page(run / "prot_ddG_sorted.csv", sort="nope")


def test_large_file_is_paged_without_sorting(tmp_path, monkeypatch):
    import mutadock.gui.results as R

    monkeypatch.setattr(R, "MAX_SORT_ROWS", 2)
    path = write(
        tmp_path / "big_ddG_sorted.csv",
        SINGLE_HEADER,
        *[f"{i},p,A,{i},GLY,ALA,0.1,0.1,{-i}" for i in range(5)],
    )
    page = R.read_csv_page(path, sort="ddG_value")
    assert page["sorted"] is False and "sorting limit" in page["note"]
    assert page["rows"][0]["position"] == "0"  # file order kept


# --------------------------------------------------------------- the real run
@pytest.mark.skipif(not DEMO.is_dir(), reason="demo run not present")
def test_real_demo_run():
    s = run_summary(DEMO)
    by = {sec["key"]: sec for sec in s["sections"]}
    assert s["is_run"]
    for key in ("single", "double", "triple", "docking", "mutations"):
        assert by[key]["status"] == "valid", (key, by[key]["detail"])
    assert by["single"]["rows"] == 931
    assert s["headline"]["best_ddg"] == pytest.approx(-26.53, abs=0.01)
    assert s["headline"]["best_affinity"] == pytest.approx(-5.669, abs=0.001)
    assert any(r["name"] == "report.html" for r in s["artifacts"]["reports"])


# ------------------------------------------------- allow-list & null ordering
def test_symlinked_results_outside_roots_are_skipped(tmp_path):
    """A symlink in a run folder must not leak file contents into a summary."""
    secret = tmp_path / "secret_ddG_sorted.csv"
    write(secret, SINGLE_HEADER, "1,prot,A,1,GLY,ALA,0.1,0.1,-99.0")
    d = tmp_path / "run"
    d.mkdir()
    (d / "x_ddG_sorted.csv").symlink_to(secret)
    (d / "reports").mkdir()
    (d / "reports" / "report.html").symlink_to(secret)

    def allowed(path):
        try:
            return path.resolve(strict=True).is_relative_to(d.resolve())
        except OSError:
            return False

    open_summary = run_summary(d)
    assert open_summary["sections"][0]["status"] == "valid"  # no filter: read
    guarded = run_summary(d, allowed=allowed)
    assert guarded["sections"][0]["status"] == "missing"
    assert guarded["artifacts"]["reports"] == []
    assert not guarded["is_run"]


def test_descending_sort_keeps_missing_values_last(tmp_path):
    path = write(
        tmp_path / "x_ddG_sorted.csv",
        SINGLE_HEADER,
        "1,prot,A,1,GLY,ALA,0.1,0.1,-1.0",
        "2,prot,A,2,GLY,SER,0.1,0.1,",
        "3,prot,A,3,GLY,CYS,0.1,0.1,5.0",
    )
    desc = read_csv_page(path, sort="ddG_value", desc=True)
    assert [r["ddG_value"] for r in desc["rows"]] == ["5.0", "-1.0", None]
    asc = read_csv_page(path, sort="ddG_value")
    assert [r["ddG_value"] for r in asc["rows"]] == ["-1.0", "5.0", None]
