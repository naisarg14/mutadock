"""The GUI must work from an installed wheel, not just from a source tree."""

from __future__ import annotations

import re
import tomllib
import zipfile
from importlib.resources import files
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]


def test_page_is_readable_as_package_data():
    """The server reads the page this way; it must not depend on __file__."""
    page = files("mutadock.gui").joinpath("static/index.html").read_text("utf-8")
    assert page.lstrip().startswith("<!doctype html>")
    assert "__NONCE__" in page and "__CSRF__" in page


def test_md_gui_console_script_is_declared():
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    assert data["project"]["scripts"]["md_gui"] == "mutadock.gui.server:main"


def test_gui_modules_import_no_third_party():
    """Keeps the viewer usable even where pandas/rdkit are missing or broken."""
    third_party = ("pandas", "numpy", "rdkit", "matplotlib", "jinja2", "pptx", "Bio")
    for path in sorted((REPO / "src" / "mutadock" / "gui").glob("*.py")):
        text = path.read_text(encoding="utf-8")
        for mod in third_party:
            # ``^\s*`` also catches a lazy import inside a function body.
            hit = re.search(rf"^\s*(import|from)\s+{mod}\b", text, re.M)
            assert not hit, f"{path.name} imports {mod}: {hit.group(0)!r}"


@pytest.mark.slow
def test_wheel_contains_the_page():
    """`python -m build --wheel` must ship static/index.html."""
    build = pytest.importorskip("build")  # noqa: F841
    import subprocess
    import sys
    import tempfile

    with tempfile.TemporaryDirectory() as out:
        res = subprocess.run(
            [sys.executable, "-m", "build", "--wheel", "--outdir", out, str(REPO)],
            capture_output=True,
            text=True,
            timeout=900,
        )
        assert res.returncode == 0, res.stderr[-3000:]
        wheels = list(Path(out).glob("*.whl"))
        assert len(wheels) == 1, wheels
        names = zipfile.ZipFile(wheels[0]).namelist()
    assert "mutadock/gui/static/index.html" in names
    assert "mutadock/gui/server.py" in names
    assert "mutadock/gui/results.py" in names
