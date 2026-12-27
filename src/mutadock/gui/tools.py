################################################################################
#                           PROJECT INFORMATION                                #
#                              Name: MUTADOCK                                  #
#                           Author: Naisarg Patel                              #
#                                                                              #
#       Copyright (C) 2026 Naisarg Patel (https://github.com/naisarg14)        #
#                                                                              #
#          Project: https://github.com/naisarg14/mutadock                      #
#                                                                              #
#   This program is free software; you can redistribute it and/or modify it    #
#  under the terms of the GNU General Public License version 3 as published    #
#  by the Free Software Foundation.                                            #
#                                                                              #
#  This program is distributed in the hope that it will be useful, but         #
#  WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY  #
#  or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License    #
#  for more details.                                                           #
################################################################################
"""Tool specifications for ``md_gui``: argparse is the authority.

Field definitions (flags, types, defaults, choices, ``nargs``, required,
mutually exclusive groups) are read from each CLI's own ``build_parser()``.
:data:`OVERLAYS` adds presentation only — labels, which widget to draw (file /
directory pickers), basic vs. advanced placement, run-cost category, cautions —
plus the handful of rules the CLIs enforce *after* parsing.

:meth:`ToolRegistry.prepare` turns form values into the exact argv, validates it
by parsing it with the real parser (errors raised instead of ``sys.exit``), and
returns the command to execute and the command to display.
"""

from __future__ import annotations

import argparse
import contextlib
import logging
import math
import os
import shlex
import subprocess
import sys
import threading
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, NoReturn

from . import entrypoints
from .paths import PathError, PathPolicy

__all__ = ["ToolRegistry", "Prepared", "OVERLAYS", "display_command"]

PDB_EXTS = [".pdb", ".cif"]

# ---------------------------------------------------------------------------
# Presentation overlay. ``kinds`` maps dest -> widget: "file" (existing input),
# "dir" (existing directory), "outfile"/"outdir" (may not exist yet). ``basic``
# lists dests shown outside the "Advanced" fold. ``cost`` is one of
# light | moderate | hours; ``category`` "light" tools bypass the compute queue.
# ---------------------------------------------------------------------------
_DDG_BASIC = ["protocol"]

OVERLAYS: dict[str, dict[str, Any]] = {
    "md_quick": {
        "title": "Quick run",
        "tab": "quick",
        "category": "compute",
        "cost": "moderate",
        "summary": "Fetch/load a structure, apply one mutation, compute its ΔΔG, "
        "dock a ligand against the mutant and write a report.",
        "kinds": {
            "input": ("file", PDB_EXTS),
            "ligand_file": ("file", [".sdf", ".mol2", ".pdbqt"]),
            "output_dir": ("outdir", None),
            "config": ("file", [".txt", ".conf", ".cfg"]),
        },
        "basic": [
            "pdb_id",
            "input",
            "mutation",
            "ligand_code",
            "ligand_file",
            "output_dir",
            "protocol",
        ],
    },
    "md_mutate": {
        "title": "Mutation scan",
        "tab": "mutate",
        "category": "compute",
        "cost": "hours",
        "summary": "Full ΔΔG scan: enumerate substitutions, score singles, "
        "doubles and triples, and write top mutant PDBs.",
        "kinds": {"input": ("file", PDB_EXTS), "output_dir": ("outdir", None)},
        "basic": ["input", "pdb_id", "double", "triple", "output_dir", "protocol"],
    },
    "md_dock": {
        "title": "Batch docking",
        "tab": "dock",
        "category": "compute",
        "cost": "hours",
        "summary": "Dock every ligand against every receptor with AutoDock Vina.",
        "kinds": {
            "receptor_txt": ("file", [".txt"]),
            "ligand_txt": ("file", [".txt"]),
            "config": ("file", [".txt", ".conf", ".cfg"]),
            "autosite": ("file", [".pdb"]),
            "output_dir": ("outdir", None),
        },
        "basic": ["receptor_txt", "ligand_txt", "config", "output_dir", "seed"],
        "required": ["receptor_txt", "ligand_txt"],
    },
    "md_report": {
        "title": "Report",
        "tab": "report",
        "category": "light",
        "cost": "light",
        "summary": "Build the self-contained HTML + PPTX report for a run folder.",
        "kinds": {"dir": ("dir", None), "output_dir": ("outdir", None)},
        "basic": ["dir", "output_dir", "top_n", "title"],
    },
    "md_csv_generator": {
        "title": "Enumerate substitutions",
        "tab": "steps",
        "category": "light",
        "cost": "light",
        "summary": "List every single-residue substitution scored by a "
        "substitution matrix.",
        "kinds": {
            "input": ("file", PDB_EXTS),
            "positive": ("outfile", [".csv"]),
            "all": ("outfile", [".csv"]),
            "matrix_file": ("file", None),
        },
        "basic": ["input", "positive", "all", "matrix"],
    },
    "md_ddg_single": {
        "title": "Single ΔΔG",
        "tab": "steps",
        "category": "compute",
        "cost": "moderate",
        "summary": "PyRosetta ΔΔG for every mutation in a CSV.",
        "kinds": {
            "pdb": ("file", PDB_EXTS),
            "input": ("file", [".csv"]),
            "output": ("outfile", [".csv"]),
        },
        "basic": ["pdb", "input", "output", "resume", *_DDG_BASIC],
    },
    "md_ddg_double": {
        "title": "Double ΔΔG",
        "tab": "steps",
        "category": "compute",
        "cost": "hours",
        "summary": "ΔΔG for pairs of the top-N single mutations.",
        "kinds": {
            "pdb": ("file", PDB_EXTS),
            "input": ("file", [".csv"]),
            "output": ("outfile", [".csv"]),
        },
        "basic": ["pdb", "input", "num", "output", "resume", *_DDG_BASIC],
    },
    "md_ddg_triple": {
        "title": "Triple ΔΔG",
        "tab": "steps",
        "category": "compute",
        "cost": "hours",
        "summary": "ΔΔG for triples built from the top-N double mutations.",
        "kinds": {
            "pdb": ("file", PDB_EXTS),
            "input": ("file", [".csv"]),
            "output": ("outfile", [".csv"]),
        },
        "basic": ["pdb", "input", "num", "output", "resume", *_DDG_BASIC],
    },
    "md_generate_pdb": {
        "title": "Mutant PDBs",
        "tab": "steps",
        "category": "compute",
        "cost": "moderate",
        "summary": "Write mutant PDB file(s) for one mutation or a CSV list.",
        "kinds": {
            "input": ("file", PDB_EXTS),
            "csv": ("file", [".csv"]),
            "output_folder": ("outdir", None),
        },
        "basic": ["input", "mutation", "csv", "output_folder", "compound"],
        "one_of": [["mutation", "csv"]],
    },
    "md_csv_sort": {
        "title": "Sort CSV",
        "tab": "steps",
        "category": "light",
        "cost": "light",
        "summary": "Sort a CSV by a column name or number.",
        "kinds": {"input": ("file", [".csv"]), "output": ("outfile", [".csv"])},
        "basic": ["input", "output", "a", "d", "name", "num"],
    },
    "md_vina_dock": {
        "title": "Single Vina dock",
        "tab": "steps",
        "category": "compute",
        "cost": "moderate",
        "summary": "Dock one prepared ligand into one prepared receptor.",
        "kinds": {
            "receptor": ("file", [".pdbqt"]),
            "ligand": ("file", [".pdbqt"]),
            "output": ("outfile", [".pdbqt"]),
        },
        "basic": ["receptor", "ligand", "output", "center", "box_size", "seed"],
    },
}

_LABEL_OVERRIDES = {
    "a": "Ascending",
    "d": "Descending",
    "pdb_id": "PDB ID",
    "top_n": "Top N",
    "reu_to_kcal": "REU → kcal factor",
    "spm": "Single mutant PDBs",
    "dpm": "Double mutant PDBs",
    "tpm": "Triple mutant PDBs",
    "double": "Top singles for double ΔΔG",
    "triple": "Top doubles for triple ΔΔG",
}


def _label(dest: str) -> str:
    return _LABEL_OVERRIDES.get(dest) or dest.replace("_", " ").capitalize()


# ------------------------------------------------------------------ cautions
def _num(values: dict, dest: str, default: float) -> float:
    raw = values.get(dest)
    if raw is None or raw == "":
        return default
    try:
        return float(raw)
    except (TypeError, ValueError):
        return default


def _cautions(tool: str, values: dict, defaults: dict) -> list[str]:
    out: list[str] = []
    proto = values.get("protocol") or defaults.get("protocol")
    if "protocol" in defaults:
        if proto == "fast":
            out.append(
                "Protocol 'fast' is screening only: a single repack with no "
                "minimization can mis-rank mutations. Never report fast numbers "
                "as results."
            )
        if proto == "cartesian" and _num(values, "replicates", 1) < 3:
            out.append("Protocol 'cartesian' is best run with replicates = 3.")
    if tool == "md_mutate":
        s = int(_num(values, "double", defaults.get("double", 100)))
        t = int(_num(values, "triple", defaults.get("triple", 40)))
        out.append(
            f"md_mutate usually takes HOURS. The single ΔΔG pass covers every "
            f"substitution; doubles: C({s},2) = {math.comb(max(s, 0), 2)} pairs; "
            f"triples: C({t},3) = {math.comb(max(t, 0), 3)} combinations. "
            "Pilot with small -s/-t first."
        )
        if values.get("no_append"):
            out.append("--no-append recomputes everything from scratch.")
    if tool == "md_dock":
        if values.get("ignore_existing"):
            out.append("--ignore_existing re-docks pairs that already finished.")
        if str(values.get("seed", "")).strip() == "0":
            out.append("Seed 0 means a random seed: the run is not reproducible.")
    if tool in ("md_ddg_double", "md_ddg_triple"):
        n = int(_num(values, "num", defaults.get("num", 50)))
        k = 2 if tool == "md_ddg_double" else 3
        out.append(
            f"C({n},{k}) = {math.comb(max(n, 0), k)} combinations; each is a "
            "full ΔΔG calculation."
        )
    return out


# ----------------------------------------------------------- display command
def display_command(tool: str, args: list[str], platform: str | None = None) -> str:
    """User-facing command line, quoted for the backend's platform."""
    platform = platform or os.name
    if platform == "nt":
        return subprocess.list2cmdline([tool, *args])
    return shlex.join([tool, *args])


# ------------------------------------------------------------------ argparse
class _ParseError(Exception):
    pass


def _raise_error(message: str) -> NoReturn:
    raise _ParseError(message)


def _raise_exit(status: int = 0, message: str | None = None) -> NoReturn:
    raise _ParseError(message or f"parser exited with status {status}")


def _kind_of(action: argparse.Action) -> str:
    if isinstance(action, argparse.BooleanOptionalAction):
        return "tristate"
    if isinstance(action, argparse._StoreTrueAction | argparse._StoreFalseAction):
        return "flag"
    if action.choices:
        return "choice"
    if action.type is int:
        return "int"
    if action.type is float:
        return "float"
    return "text"


def _jsonable(v: Any) -> Any:
    if isinstance(v, str | int | float | bool) or v is None:
        return v
    if isinstance(v, list | tuple):
        return [_jsonable(x) for x in v]
    return str(v)


@dataclass
class Prepared:
    """Result of :meth:`ToolRegistry.prepare`."""

    tool: str
    args: list[str] = field(default_factory=list)
    errors: dict[str, str] = field(default_factory=dict)
    cautions: list[str] = field(default_factory=list)
    display: str = ""
    exec_argv: list[str] = field(default_factory=list)
    cwd: str = ""
    output: str | None = None
    results_dir: str | None = None
    category: str = "compute"
    cost: str = "moderate"

    @property
    def ok(self) -> bool:
        return not self.errors

    def to_json(self) -> dict:
        return {
            "tool": self.tool,
            "ok": self.ok,
            "args": self.args,
            "errors": self.errors,
            "cautions": self.cautions,
            "display": self.display,
            "cwd": self.cwd,
            "output": self.output,
            "results_dir": self.results_dir,
            "category": self.category,
            "cost": self.cost,
        }


@contextlib.contextmanager
def _captured_import_errors():
    """Collect ERROR records logged while a CLI module is imported.

    Several CLI modules log a full explanation ("install pyrosetta with ...")
    and then call ``sys.exit(2)`` at import time. ``SystemExit(2)`` stringifies
    to "2", so without this the GUI could only report the exit code while the
    one useful sentence went to the server's console.
    """
    records: list[str] = []

    class _Collect(logging.Handler):
        def emit(self, record: logging.LogRecord) -> None:
            if record.levelno >= logging.ERROR:
                records.append(record.getMessage())

    handler = _Collect()
    root = logging.getLogger()
    root.addHandler(handler)
    try:
        yield records
    finally:
        root.removeHandler(handler)


def _explain_load_failure(exc: BaseException, captured: list[str]) -> str:
    """Turn an import failure into something a user can act on."""
    if captured:
        # First line names the problem; the rest is the install recipe.
        lines = [ln for ln in captured[0].splitlines() if ln.strip()]
        if lines:
            head = lines[0].rstrip(".")
            hint = next((ln.strip() for ln in lines[1:] if "pip install" in ln), "")
            return f"{head}. {hint}".strip() if hint else head
    if isinstance(exc, SystemExit):
        return (
            "the command exited while being imported "
            f"(exit status {exc.code}), usually a missing optional dependency"
        )
    return f"{type(exc).__name__}: {exc}"


class ToolRegistry:
    """Introspects every GUI tool once and prepares validated commands."""

    def __init__(
        self,
        policy: PathPolicy,
        tools: tuple[str, ...] = entrypoints.GUI_TOOLS,
        parser_loader: Callable[[str], argparse.ArgumentParser] = (
            entrypoints.load_parser
        ),
    ) -> None:
        self.policy = policy
        self._loader = parser_loader
        self._lock = threading.Lock()
        self.specs: dict[str, dict] = {}
        self._parsers: dict[str, argparse.ArgumentParser] = {}
        for tool in tools:
            self.specs[tool] = self._introspect(tool)

    # -------------------------------------------------------------- introspect
    def _introspect(self, tool: str) -> dict:
        ov = OVERLAYS.get(tool, {})
        spec: dict[str, Any] = {
            "name": tool,
            "title": ov.get("title", tool),
            "tab": ov.get("tab", "steps"),
            "category": ov.get("category", "compute"),
            "cost": ov.get("cost", "moderate"),
            "summary": ov.get("summary", ""),
            "available": True,
            "error": None,
            "fields": [],
            "groups": [],
        }
        with _captured_import_errors() as captured:
            try:
                parser = self._loader(tool)
            except BaseException as e:  # noqa: BLE001 - sys.exit at import
                spec["available"] = False
                spec["error"] = _explain_load_failure(e, captured)
                return spec
        parser.error = _raise_error  # type: ignore[method-assign]
        parser.exit = _raise_exit  # type: ignore[method-assign]
        self._parsers[tool] = parser
        if not spec["summary"]:
            spec["summary"] = parser.description or ""

        group_of: dict[str, int] = {}
        for gi, g in enumerate(parser._mutually_exclusive_groups):
            dests = [a.dest for a in g._group_actions]
            spec["groups"].append({"id": gi, "required": g.required, "dests": dests})
            for d in dests:
                group_of[d] = gi

        kinds = ov.get("kinds", {})
        basic = ov.get("basic")
        for a in parser._actions:
            if isinstance(a, argparse._HelpAction) or not a.option_strings:
                continue
            long_flags = [o for o in a.option_strings if o.startswith("--")]
            flag = long_flags[0] if long_flags else a.option_strings[0]
            help_text = a.help or ""
            if "%(" in help_text:
                try:
                    help_text = help_text % {"default": a.default, "prog": tool}
                except (KeyError, TypeError, ValueError):
                    pass
            pk, exts = kinds.get(a.dest, (None, None))
            spec["fields"].append(
                {
                    "dest": a.dest,
                    "flag": flag,
                    "flags": list(a.option_strings),
                    "label": _label(a.dest),
                    "type": _kind_of(a),
                    "widget": pk,
                    "exts": exts,
                    "choices": _jsonable(list(a.choices)) if a.choices else None,
                    "default": _jsonable(a.default),
                    "required": bool(a.required) or a.dest in ov.get("required", []),
                    "nargs": a.nargs if isinstance(a.nargs, int) else None,
                    "metavar": a.metavar if isinstance(a.metavar, str) else None,
                    "help": help_text,
                    "group": group_of.get(a.dest),
                    "advanced": basic is not None and a.dest not in basic,
                }
            )
        return spec

    def public_specs(self) -> list[dict]:
        return list(self.specs.values())

    # ----------------------------------------------------------------- prepare
    def prepare(self, tool: str, values: Any, cwd: str | None = None) -> Prepared:
        """Build, validate and describe the command for *tool* with *values*."""
        if tool not in self.specs:
            return Prepared(tool=tool, errors={"_": f"Unknown tool: {tool}"})
        spec = self.specs[tool]
        prep = Prepared(tool=tool, category=spec["category"], cost=spec["cost"])
        if not spec["available"]:
            prep.errors["_"] = f"{tool} is unavailable: {spec['error']}"
            return prep
        if not isinstance(values, dict):
            prep.errors["_"] = "values must be an object"
            return prep

        try:
            base = self.policy.resolve_existing(
                cwd or self.policy.workdir, kind="dir", for_tool=True
            )
        except PathError as e:
            prep.errors["_cwd"] = str(e)
            return prep
        prep.cwd = str(base)

        defaults = {f["dest"]: f["default"] for f in spec["fields"]}
        args: list[str] = []
        resolved_paths: dict[str, Path] = {}
        for f in spec["fields"]:
            dest, flag, ftype = f["dest"], f["flag"], f["type"]
            v = values.get(dest)
            if ftype == "flag":
                if v is True or str(v).lower() in ("true", "1", "on"):
                    args.append(flag)
                continue
            if ftype == "tristate":
                if v is None or v == "":
                    continue
                b = v is True or str(v).lower() in ("true", "1", "on")
                if b != bool(f["default"]):
                    args.append(flag if b else "--no-" + flag[2:])
                continue
            if v is None or v == "" or v == []:
                continue
            if f["nargs"]:
                items = v if isinstance(v, list) else str(v).split()
                items = [str(x).strip() for x in items if str(x).strip()]
                if not items:
                    continue
                if f["default"] is not None and _same(items, f["default"]):
                    continue
                args.extend([flag, *items])
                continue
            if isinstance(v, list | dict):
                prep.errors[dest] = "Expected a single value."
                continue
            text = str(v).strip()
            if not text:
                continue
            widget = f["widget"]
            if widget:
                try:
                    if widget in ("file", "dir"):
                        p = self.policy.resolve_existing(
                            text, kind=widget, for_tool=True, base=base
                        )
                    else:
                        p = self.policy.resolve_output(text, base=base)
                except PathError as e:
                    prep.errors[dest] = str(e)
                    continue
                resolved_paths[dest] = p
                text = str(p)
            elif not f["required"] and _same(text, f["default"]):
                continue
            # '--flag=value' keeps values that start with '-' unambiguous.
            if text.startswith("-"):
                args.append(f"{flag}={text}")
            else:
                args.extend([flag, text])

        for group in OVERLAYS.get(tool, {}).get("one_of", []):
            if not any(values.get(d) not in (None, "", False) for d in group):
                names = " or ".join(_label(d) for d in group)
                for d in group:
                    prep.errors.setdefault(d, f"Provide {names}.")
        for d in OVERLAYS.get(tool, {}).get("required", []):
            if values.get(d) in (None, ""):
                prep.errors.setdefault(d, "Required.")

        if not prep.errors:
            parse_err = self._parse(tool, args)
            if parse_err:
                prep.errors.update(self._map_error(spec, parse_err))

        prep.args = args
        prep.cautions = _cautions(tool, values, defaults)
        prep.display = display_command(tool, args)
        prep.exec_argv = [sys.executable, "-c", entrypoints.exec_snippet(tool), *args]
        out = self._output_target(tool, values, resolved_paths, base)
        prep.output = str(out) if out else None
        prep.results_dir = self._results_dir(tool, out, resolved_paths)
        return prep

    def _parse(self, tool: str, args: list[str]) -> str | None:
        parser = self._parsers[tool]
        with self._lock:
            try:
                parser.parse_args(args)
            except _ParseError as e:
                return str(e)
        return None

    @staticmethod
    def _map_error(spec: dict, message: str) -> dict[str, str]:
        hits: dict[str, str] = {}
        for f in spec["fields"]:
            if "/".join(f["flags"]) in message or any(
                f"argument {o}" in message for o in f["flags"]
            ):
                hits[f["dest"]] = message
        return hits or {"_": message}

    @staticmethod
    def _results_dir(
        tool: str, output: Path | None, paths: dict[str, Path]
    ) -> str | None:
        """The run folder "Open results" should show.

        Distinct from :attr:`output`, which is the conflict-check target: that
        may be a single CSV/PDBQT file, and for ``md_report`` it is the
        ``reports/`` subfolder rather than the run itself.
        """
        if tool == "md_report":
            return str(paths["dir"]) if "dir" in paths else None
        if output is None:
            return None
        if output.suffix:  # a file (md_ddg_*, md_csv_sort, md_vina_dock, ...)
            return str(output.parent)
        return str(output)

    # ------------------------------------------------------- output resolution
    @staticmethod
    def _output_target(
        tool: str, values: dict, paths: dict[str, Path], base: Path
    ) -> Path | None:
        """Where *tool* will write, for conflict checks and 'Open results'.

        Explicit output arguments win; otherwise the tool's documented default
        when it is cheap to know; otherwise ``None`` (no conflict check).
        """
        for dest in ("output_dir", "output_folder", "output"):
            if dest in paths:
                return paths[dest]
        if tool == "md_quick":
            if values.get("pdb_id"):
                return base / f"mdquick_{str(values['pdb_id']).strip().upper()}"
            if "input" in paths:
                return base / f"mdquick_{paths['input'].stem}"
        if tool == "md_mutate":
            if "input" in paths:
                return paths["input"].parent
            return base
        if tool == "md_report" and "dir" in paths:
            return paths["dir"] / "reports"
        if tool == "md_generate_pdb" and "input" in paths:
            return paths["input"].parent
        if tool == "md_ddg_single" and "input" in paths:
            return Path(str(paths["input"]).removesuffix(".csv") + "_ddG.csv")
        if tool == "md_ddg_double" and "pdb" in paths:
            return Path(str(paths["pdb"]).removesuffix(".pdb") + "_double_ddg.csv")
        return None


def _same(value: Any, default: Any) -> bool:
    """Loose equality between a form value and an argparse default."""
    if default is None:
        return False
    if isinstance(value, list) or isinstance(default, list | tuple):
        if not isinstance(value, list) or not isinstance(default, list | tuple):
            return False
        return len(value) == len(default) and all(
            _same(a, b) for a, b in zip(value, default, strict=True)
        )
    if isinstance(default, bool):
        return False
    if isinstance(default, int | float):
        try:
            return float(value) == float(default)
        except (TypeError, ValueError):
            return False
    return str(value) == str(default)
