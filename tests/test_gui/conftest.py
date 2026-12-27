"""Fixtures for the md_gui tests.

Everything lives under ``tmp_path`` (a Linux filesystem, so symlink behaviour
is POSIX even when the repo sits on a Windows drive under WSL), and every
JobManager gets its own temporary state directory.
"""

from __future__ import annotations

import sys
import textwrap
from pathlib import Path

import pytest

from mutadock.gui.paths import PathPolicy


@pytest.fixture
def workdir(tmp_path: Path) -> Path:
    wd = tmp_path / "work"
    wd.mkdir()
    (wd / "prot.pdb").write_text("ATOM\n")
    (wd / "muts.csv").write_text("chain,position,wtAA,prAA\nA,1,ALA,GLY\n")
    (wd / "lig.sdf").write_text("x\n")
    (wd / "rec.txt").write_text("prot.pdb\n")
    (wd / "ligs.txt").write_text("lig.sdf\n")
    (wd / "receptor.pdbqt").write_text("x\n")
    (wd / "ligand.pdbqt").write_text("x\n")
    (wd / "run").mkdir()
    return wd


@pytest.fixture
def policy(workdir: Path) -> PathPolicy:
    return PathPolicy(workdir)


def py_argv(code: str) -> list[str]:
    """argv running *code* with the current interpreter."""
    return [sys.executable, "-c", textwrap.dedent(code)]


#: Parent that spawns a child (which writes its PID, then sleeps), then sleeps.
#: ``IGNORE_TERM`` makes both ignore SIGTERM to exercise the SIGKILL fallback.
TREE_CODE = """
import os, signal, subprocess, sys, time
pidfile = sys.argv[1]
ignore = len(sys.argv) > 2
child = (
    "import os, signal, sys, time\\n"
    + ("signal.signal(signal.SIGTERM, signal.SIG_IGN)\\n" if ignore else "")
    + "open(sys.argv[1], 'w').write(str(os.getpid()))\\n"
    + "time.sleep(600)\\n"
)
if ignore:
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
subprocess.Popen([sys.executable, "-c", child, pidfile])
print("parent started", flush=True)
time.sleep(600)
"""
