"""PathPolicy: canonicalisation and allow-listing."""

from __future__ import annotations

import os

import pytest

from mutadock.gui.paths import PathError, PathPolicy, is_windows_style


def test_relative_resolves_against_workdir(policy, workdir):
    assert policy.resolve_existing("prot.pdb") == workdir / "prot.pdb"


@pytest.mark.parametrize("raw", ["../", "../..", "/etc", "/etc/passwd", "run/../../"])
def test_escape_rejected(policy, raw):
    with pytest.raises(PathError) as ei:
        policy.resolve_existing(raw)
    assert ei.value.status in (403, 404)


def test_symlink_escape_rejected(policy, workdir, tmp_path):
    secret = tmp_path / "secret.txt"
    secret.write_text("s")
    (workdir / "link.txt").symlink_to(secret)
    (workdir / "linkdir").symlink_to(tmp_path)
    with pytest.raises(PathError):
        policy.resolve_existing("link.txt")
    with pytest.raises(PathError):
        policy.resolve_existing("linkdir/secret.txt")
    names = [e["name"] for e in policy.list_dir(None)["entries"]]
    assert "link.txt" not in names and "linkdir" not in names


def test_symlink_inside_allowed(policy, workdir):
    (workdir / "alias.pdb").symlink_to(workdir / "prot.pdb")
    assert policy.resolve_existing("alias.pdb") == workdir / "prot.pdb"


@pytest.mark.parametrize("raw", [r"C:\Users\x.pdb", "C:/x", r"\\wsl$\Ubuntu\x"])
def test_windows_paths_rejected(policy, raw):
    assert is_windows_style(raw)
    if os.name != "nt":
        with pytest.raises(PathError, match="Windows path"):
            policy.resolve_existing(raw)


def test_kind_checks(policy):
    with pytest.raises(PathError):
        policy.resolve_existing("run", kind="file")
    with pytest.raises(PathError):
        policy.resolve_existing("prot.pdb", kind="dir")


def test_output_paths(policy, workdir):
    assert policy.resolve_output("new/sub/out.csv") == workdir / "new/sub/out.csv"
    with pytest.raises(PathError):
        policy.resolve_output("new/../../out.csv")
    with pytest.raises(PathError):
        policy.resolve_output("/tmp/elsewhere/out.csv")


def test_allow_dir_and_readonly_roots(workdir, tmp_path):
    extra = tmp_path / "extra"
    extra.mkdir()
    (extra / "a.pdb").write_text("x")
    logs = tmp_path / "logs"
    logs.mkdir()
    (logs / "j.log").write_text("x")
    pol = PathPolicy(workdir, [extra], readonly_roots=[logs])
    assert pol.resolve_existing(extra / "a.pdb", for_tool=True)
    assert pol.resolve_existing(logs / "j.log")  # viewable
    with pytest.raises(PathError):
        pol.resolve_existing(logs / "j.log", for_tool=True)  # not a tool input
    assert {r["path"]: r["tool"] for r in pol.roots()} == {
        str(workdir): True,
        str(extra): True,
        str(logs): False,
    }


def test_list_dir_folders_first(policy, workdir):
    listing = policy.list_dir(None)
    kinds = [e["dir"] for e in listing["entries"]]
    assert kinds == sorted(kinds, reverse=True)
    assert listing["parent"] is None  # workdir's parent is outside the roots
    sub = policy.list_dir("run")
    assert sub["parent"] == str(workdir)


def test_empty_and_nul_rejected(policy):
    for raw in ("", "   ", "a\x00b"):
        with pytest.raises(PathError):
            policy.resolve_existing(raw)


def test_workdir_must_exist(tmp_path):
    with pytest.raises((PathError, FileNotFoundError)):
        PathPolicy(tmp_path / "missing")
