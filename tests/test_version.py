"""The package version must not drift from the distribution metadata.

``mutadock.__version__`` is hand-maintained, so a release that bumps
``pyproject.toml`` can silently leave it behind — as happened between 2.2.2 and
2.3.0. This test is the guard. It deliberately does *not* compare against the
installed distribution: an editable install freezes its metadata at install
time, so that number goes stale whenever ``pyproject.toml`` moves ahead, which
is a property of the environment rather than a fault in the source tree.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import mutadock

REPO = Path(__file__).resolve().parents[1]


def test_dunder_version_matches_pyproject():
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    assert (
        mutadock.__version__ == data["project"]["version"]
    ), "mutadock.__version__ and pyproject.toml disagree; bump both together."
