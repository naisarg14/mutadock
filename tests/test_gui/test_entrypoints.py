"""Console-script resolution and the -c execution snippet."""

from __future__ import annotations

import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

from mutadock.gui import entrypoints

REPO = Path(__file__).resolve().parents[2]


def test_static_map_matches_pyproject():
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    assert entrypoints.STATIC_ENTRY_POINTS == data["project"]["scripts"]


@pytest.mark.parametrize("tool", entrypoints.GUI_TOOLS)
def test_every_gui_tool_resolves_and_builds_a_parser(tool):
    import importlib

    module, func = entrypoints.resolve(tool)
    mod = importlib.import_module(module)
    assert callable(getattr(mod, func))
    parser = entrypoints.load_parser(tool)
    assert parser._actions  # noqa: SLF001


def test_unknown_tool_raises():
    with pytest.raises(KeyError):
        entrypoints.resolve("md_nope")


def _help(tool: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-c", entrypoints.exec_snippet(tool), "--help"],
        capture_output=True,
        text=True,
        timeout=120,
    )


@pytest.mark.parametrize("tool", ["md_report", "md_csv_sort"])
def test_exec_snippet_runs_real_entry_point(tool):
    res = _help(tool)
    assert res.returncode == 0, res.stderr
    assert res.stdout.startswith(f"usage: {tool}")


def test_exec_snippet_propagates_exit_code():
    res = subprocess.run(
        [sys.executable, "-c", entrypoints.exec_snippet("md_report")],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert res.returncode == 2  # argparse: missing required -d
    assert "md_report" in res.stderr


@pytest.mark.slow
@pytest.mark.parametrize("tool", entrypoints.GUI_TOOLS)
def test_help_for_every_tool_lists_every_gui_flag(tool):
    """Drift check against the *running* CLI, not just the parser builder."""
    res = _help(tool)
    assert res.returncode == 0, res.stderr
    parser = entrypoints.load_parser(tool)
    for action in parser._actions:  # noqa: SLF001
        for flag in action.option_strings:
            assert flag in res.stdout, f"{tool}: {flag} missing from --help"
