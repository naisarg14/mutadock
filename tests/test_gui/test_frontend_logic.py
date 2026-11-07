"""Run the page's own form-state helpers against real tool specs.

The rest of the UI coverage is static (the page is served as one file and the
browser lives outside this test environment), but the restore logic is worth
executing: a wrong exclusive-group choice shows the user one flag while the
command carries another. ``form_state_checks.js`` lifts the helpers straight
out of ``index.html`` and drives them with specs produced by the real
``ToolRegistry``, so neither side can drift. Skipped where Node is unavailable.
"""

from __future__ import annotations

import json
import shutil
import subprocess
from importlib.resources import files
from pathlib import Path

import pytest

from mutadock.gui.paths import PathPolicy
from mutadock.gui.tools import ToolRegistry

HERE = Path(__file__).parent
HARNESS = HERE / "form_state_checks.js"

pytestmark = pytest.mark.skipif(
    shutil.which("node") is None, reason="node not installed"
)


def test_form_state_helpers_behave(tmp_path, workdir):
    registry = ToolRegistry(PathPolicy(workdir), tools=("md_quick", "md_csv_sort"))
    specs = {s["name"]: s for s in registry.public_specs()}
    for name, spec in specs.items():
        assert spec["available"], (name, spec["error"])
        assert spec["groups"], f"{name} has no exclusive group to exercise"
    spec_file = tmp_path / "specs.json"
    spec_file.write_text(json.dumps(specs), encoding="utf-8")
    page = Path(str(files("mutadock.gui").joinpath("static/index.html")))

    res = subprocess.run(
        ["node", str(HARNESS), str(page), str(spec_file)],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    assert "all checks passed" in res.stdout
    assert "FAIL" not in res.stdout
