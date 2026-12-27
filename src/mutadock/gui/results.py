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
"""Run-folder summaries and paginated CSV access for the md_gui results view.

Result kinds are kept apart — single / double / triple ΔΔG, docking and the
enumerated substitutions — because they carry different columns and units.
Every section reports an explicit status instead of letting a missing or broken
file look like "no results":

``missing``     no file of this kind in the folder
``empty``       the file exists but holds no data rows
``invalid``     unreadable, or an expected column is absent
``incomplete``  a checkpoint CSV exists without its ``*_sorted`` companion, or
                the sorted file has fewer rows than the checkpoint (a run still
                going, or one that was interrupted)
``valid``       readable, with the expected columns

Missing cell values stay ``None`` (rendered "—"), never 0. File discovery
reuses :mod:`mutadock.report.data`'s classification rules so the GUI and the
HTML/PPTX report always agree on which file is "the" result of each kind.
Reading uses the stdlib :mod:`csv` module, so the results view works even where
pandas is unavailable.
"""

from __future__ import annotations

import csv
import math
from collections.abc import Callable
from pathlib import Path
from typing import Any

__all__ = [
    "SECTIONS",
    "MAX_PAGE",
    "MAX_SORT_ROWS",
    "run_summary",
    "read_csv_page",
    "classify_file",
]

#: Hard ceiling on rows returned by one ``/api/csv`` call.
MAX_PAGE = 1000
#: Above this row count a file is paged but not sorted server-side.
MAX_SORT_ROWS = 200_000
#: Rows shown per section in the run summary.
PREVIEW_ROWS = 15

#: ``(path) -> bool``: may this entry be read? (``None`` = no filtering.)
Allowed = Callable[[Path], bool] | None

SECTIONS: dict[str, dict[str, Any]] = {
    "single": {
        "label": "Single ΔΔG",
        "value": "ddG_value",
        "required": ("chain", "position", "wtAA", "prAA", "ddG_value"),
        "units": "REU — Rosetta Energy Units, not kcal/mol. Lower = more stabilizing.",
    },
    "double": {
        "label": "Double ΔΔG",
        "value": "double_ddG_value",
        "required": ("combination", "double_ddG_value"),
        "units": "REU (not kcal/mol). Lower = more stabilizing.",
    },
    "triple": {
        "label": "Triple ΔΔG",
        "value": "triple_ddG_value",
        "required": ("combination", "triple_ddG_value"),
        "units": "REU (not kcal/mol). Lower = more stabilizing.",
    },
    "docking": {
        "label": "Docking",
        "value": "affinity",
        "required": ("name", "affinity"),
        "units": (
            "kcal/mol (AutoDock Vina). Lower = stronger predicted binding. "
            "Only comparable against affinities scored in the same box with "
            "the same seed."
        ),
    },
    "mutations": {
        "label": "Substitutions",
        "value": None,
        "required": ("chain", "position", "wtAA", "prAA"),
        "units": "Candidate substitutions enumerated for the ΔΔG scan.",
    },
}

_BOX_COLS = ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")
_REPORT_NAMES = ("report.html", "report.pptx")

#: Roles whose pipeline step writes a ``*_sorted`` final file.
_SORTED_ROLES = frozenset({"single", "double", "triple"})


# --------------------------------------------------------------------- helpers
def _num(value: Any) -> float | None:
    """Finite float, or ``None`` — never a silent 0."""
    if value is None or value == "":
        return None
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _cell(raw: str) -> str | None:
    text = raw.strip()
    return text or None


def _sniff(path: Path) -> tuple[list[str], int]:
    """Return ``(header, data_row_count)`` without keeping the rows."""
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        try:
            header = [h.strip() for h in next(reader)]
        except StopIteration:
            return [], 0
        count = sum(1 for row in reader if any(c.strip() for c in row))
    return header, count


def _read_all(path: Path) -> tuple[list[str], list[list[str | None]]]:
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        try:
            header = [h.strip() for h in next(reader)]
        except StopIteration:
            return [], []
        rows = [
            [_cell(c) for c in row] for row in reader if any(c.strip() for c in row)
        ]
    return header, rows


def _row_dicts(
    header: list[str], rows: list[list[str | None]]
) -> list[dict[str, str | None]]:
    out = []
    for row in rows:
        padded = list(row) + [None] * (len(header) - len(row))
        out.append(dict(zip(header, padded[: len(header)], strict=True)))
    return out


def _role_of(name: str) -> str | None:
    """Classify a CSV filename, using report.data's substring rules."""
    low = name.lower()
    if "double_ddg" in low:
        return "double"
    if "triple_ddg" in low:
        return "triple"
    if "_ddg" in low:
        return "single"
    if "mutations" in low:
        return "mutations"
    if "docking" in low:
        return "docking"
    return None


def _glob(run_dir: Path, pattern: str, allowed: Allowed = None) -> list[Path]:
    """``run_dir.glob`` minus entries whose real target escapes the roots.

    A symlink inside a run folder can point anywhere; reading one would leak
    file contents through the summary even though ``/api/csv`` would refuse
    the same path. Mirrors ``PathPolicy.list_dir``.
    """
    out = []
    for path in sorted(run_dir.glob(pattern)):
        if allowed is not None and not allowed(path):
            continue
        out.append(path)
    return out


def _candidates(run_dir: Path, allowed: Allowed = None) -> dict[str, list[Path]]:
    """All CSVs grouped by role, ``*_sorted`` variants first."""
    found: dict[str, list[Path]] = {role: [] for role in SECTIONS}
    for path in _glob(run_dir, "*.csv", allowed):
        role = _role_of(path.name)
        if role is None:
            continue
        found[role].append(path)
    for role, paths in found.items():
        if role == "mutations":
            # Prefer the plain mutations file over the larger *_all variant.
            paths.sort(key=lambda p: ("_all" in p.name.lower(), p.name))
        paths.sort(key=lambda p: not p.stem.lower().endswith("_sorted"))
    return found


def classify_file(path: Path, role: str) -> dict[str, Any]:
    """Status, header and row count for one result CSV."""
    spec = SECTIONS[role]
    info: dict[str, Any] = {
        "path": str(path),
        "name": path.name,
        "status": "valid",
        "columns": [],
        "rows": 0,
        "missing_columns": [],
    }
    try:
        header, count = _sniff(path)
        info["size"] = path.stat().st_size
        info["mtime"] = path.stat().st_mtime
    except OSError as e:
        info["status"] = "invalid"
        info["detail"] = f"Cannot read: {e}"
        return info
    info["columns"] = header
    info["rows"] = count
    if not header:
        info["status"] = "invalid"
        info["detail"] = "No header row."
        return info
    missing = [c for c in spec["required"] if c not in header]
    if missing:
        info["status"] = "invalid"
        info["missing_columns"] = missing
        info["detail"] = "Missing expected column(s): " + ", ".join(missing)
        return info
    if count == 0:
        info["status"] = "empty"
        info["detail"] = "The file has a header but no data rows."
    return info


# ----------------------------------------------------------------- the summary
def _section(
    run_dir: Path, role: str, allowed: Allowed = None, active: bool = False
) -> dict[str, Any]:
    spec = SECTIONS[role]
    section: dict[str, Any] = {
        "key": role,
        "label": spec["label"],
        "units": spec["units"],
        "value_column": spec["value"],
        "status": "missing",
        "detail": None,
        "file": None,
        "files": [],
        "columns": [],
        "rows": 0,
        "missing_columns": [],
        "preview": [],
        "metadata": {},
    }
    paths = _candidates(run_dir, allowed).get(role) or []
    if not paths:
        section["detail"] = "No file of this kind in this folder."
        return section

    section["files"] = [str(p) for p in paths]
    chosen = paths[0]
    info = classify_file(chosen, role)
    section["file"] = info["path"]
    section["status"] = info["status"]
    section["detail"] = info.get("detail")
    section["columns"] = info["columns"]
    section["rows"] = info["rows"]
    section["missing_columns"] = info["missing_columns"]

    # Checkpoint vs. sorted: a final file that lags the checkpoint means the
    # run is still going (or stopped part-way). Only the ΔΔG steps write a
    # ``*_sorted`` companion — md_dock and md_csv_generator never do, so their
    # single file is the final one.
    sorted_paths = [p for p in paths if p.stem.lower().endswith("_sorted")]
    plain = [p for p in paths if not p.stem.lower().endswith("_sorted")]
    if role in _SORTED_ROLES and plain and info["status"] in ("valid", "empty"):
        try:
            _, plain_rows = _sniff(plain[0])
        except OSError:
            plain_rows = 0
        if not sorted_paths:
            # md_mutate writes a *_sorted copy; md_ddg_single/double/triple on
            # their own never do, so a lone checkpoint is a finished result —
            # not evidence of a half-done run. Only an active job says that.
            if active:
                section["status"] = "incomplete"
                section["detail"] = (
                    f"A job is still writing to this folder; {plain[0].name} "
                    f"currently holds {plain_rows} "
                    f"row{'' if plain_rows == 1 else 's'}."
                )
            else:
                section["detail"] = (
                    f"{plain[0].name} has no *_sorted copy (md_ddg_* writes one "
                    "only as part of md_mutate). Shown sorted by value."
                )
        elif plain_rows > info["rows"]:
            section["status"] = "incomplete"
            section["detail"] = (
                f"{chosen.name} has {info['rows']} rows but the checkpoint "
                f"{plain[0].name} already has {plain_rows}. The run is "
                "probably still going."
            )
    if section["status"] not in ("valid", "incomplete"):
        return section

    try:
        header, rows = _read_all(chosen)
    except OSError as e:
        section["status"] = "invalid"
        section["detail"] = f"Cannot read: {e}"
        return section

    dicts = _row_dicts(header, rows)
    value_col = spec["value"]
    if value_col and value_col in header:
        # Best first (most stabilizing / strongest binder). Rows without a
        # usable number sink to the bottom instead of counting as 0.
        dicts.sort(
            key=lambda r: (
                _num(r.get(value_col)) is None,
                _num(r.get(value_col)) or 0.0,
            )
        )
        values = [v for v in (_num(r.get(value_col)) for r in dicts) if v is not None]
        if values:
            section["metadata"]["best"] = values[0]
            section["metadata"]["worst"] = values[-1]
            section["metadata"]["n_values"] = len(values)
            if role != "docking":
                section["metadata"]["n_stabilizing"] = sum(1 for v in values if v < 0)
    section["preview"] = dicts[:PREVIEW_ROWS]
    section["metadata"].update(_section_metadata(role, header, dicts))
    return section


def _section_metadata(
    role: str, header: list[str], rows: list[dict[str, str | None]]
) -> dict[str, Any]:
    """Scientific context carried in the CSV itself (protocol, seed, box …)."""
    meta: dict[str, Any] = {}
    if not rows:
        return meta
    first = rows[0]
    if role in ("single", "double", "triple"):
        if "ddG_protocol" in header:
            protocols = sorted({p for r in rows if (p := r.get("ddG_protocol"))})
            if protocols:
                meta["protocol"] = protocols[0] if len(protocols) == 1 else protocols
        if "n_replicates" in header:
            reps = [
                int(v) for r in rows if (v := _num(r.get("n_replicates"))) is not None
            ]
            if reps:
                meta["replicates"] = max(reps)
        if "ddG_kcal" in header and "ddG_value" in header:
            factors = []
            for r in rows:
                reu, kcal = _num(r.get("ddG_value")), _num(r.get("ddG_kcal"))
                if reu is not None and kcal is not None and abs(reu) > 1e-9:
                    factors.append(kcal / reu)
            if factors:
                factors.sort()
                meta["reu_to_kcal"] = round(factors[len(factors) // 2], 4)
        meta["has_sd"] = "ddG_sd" in header
    if role == "docking":
        seeds = sorted({sv for r in rows if (sv := r.get("seed"))})
        if seeds:
            meta["seed"] = seeds[0] if len(seeds) == 1 else seeds
        if all(c in header for c in _BOX_COLS):
            boxes = {tuple(r.get(c) for c in _BOX_COLS) for r in rows}
            if len(boxes) == 1:
                box = first
                meta["box"] = {
                    "center": [_num(box.get(c)) for c in _BOX_COLS[:3]],
                    "size": [_num(box.get(c)) for c in _BOX_COLS[3:]],
                }
            else:
                meta["box"] = "varies"
        if "exhaustiveness" in header:
            ex = {r.get("exhaustiveness") for r in rows if r.get("exhaustiveness")}
            if len(ex) == 1:
                meta["exhaustiveness"] = ex.pop()
    return meta


def _docking_progress(run_dir: Path, allowed: Allowed = None) -> dict[str, Any] | None:
    """Pairs recorded in ``*_completed.txt`` (md_dock's resume checkpoint)."""
    files = _glob(run_dir, "*_completed.txt", allowed)
    if not files:
        return None
    done = 0
    for path in files:
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                done += sum(1 for line in fh if line.strip())
        except OSError:
            continue
    return {"files": [p.name for p in files], "completed_pairs": done}


def _artifacts(run_dir: Path, allowed: Allowed = None) -> dict[str, Any]:
    """Reports, mutant PDBs and docked poses available for viewing."""
    reports = []
    report_dir = run_dir / "reports"
    for base in (report_dir, run_dir):
        for name in _REPORT_NAMES:
            candidate = base / name
            if candidate.is_file() and (allowed is None or allowed(candidate)):
                reports.append(
                    {
                        "name": name,
                        "path": str(candidate),
                        "kind": "html" if name.endswith(".html") else "pptx",
                        "mtime": candidate.stat().st_mtime,
                    }
                )
        if reports:
            break
    figures = []
    fig_dir = report_dir / "figures"
    if fig_dir.is_dir():
        figures = [
            {"name": p.name, "path": str(p)}
            for p in _glob(fig_dir, "*", allowed)
            if p.suffix.lower() in (".png", ".svg", ".jpg", ".jpeg")
        ]
    poses = [
        {"name": p.name, "path": str(p)}
        for p in _glob(run_dir, "*_out.sdf", allowed)[:200]
    ]
    mutant_dirs = [d for d in _glob(run_dir, "mutation_*", allowed) if d.is_dir()]
    n_mutants = sum(len(list(d.glob("*.pdb"))) for d in mutant_dirs)
    n_mutants += len(list(run_dir.glob("*.pdb")))
    logs = [
        {"name": p.name, "path": str(p)}
        for p in _glob(run_dir, "*_log.txt", allowed)[:200]
    ]
    return {
        "reports": reports,
        "figures": figures,
        "poses": poses,
        "logs": logs,
        "mutant_dirs": [str(d) for d in mutant_dirs],
        "n_mutant_pdbs": n_mutants,
    }


def run_summary(
    run_dir: Path, allowed: Allowed = None, active: bool = False
) -> dict[str, Any]:
    """Typed summary of everything MUTADOCK wrote into *run_dir*.

    Args:
        run_dir: The folder to read.
        allowed: Predicate deciding whether an entry may be read; entries that
            resolve outside the caller's allow-list are skipped.
        active: True when a GUI job is currently writing here, which turns a
            lone checkpoint file into an ``incomplete`` section.
    """
    run_dir = Path(run_dir)
    sections = [_section(run_dir, role, allowed, active) for role in SECTIONS]
    by_key = {s["key"]: s for s in sections}
    docking_progress = _docking_progress(run_dir, allowed)
    if docking_progress:
        by_key["docking"]["metadata"]["completed_pairs"] = docking_progress[
            "completed_pairs"
        ]
        if (
            by_key["docking"]["status"] == "valid"
            and docking_progress["completed_pairs"] > by_key["docking"]["rows"]
        ):
            by_key["docking"]["status"] = "incomplete"
            by_key["docking"]["detail"] = (
                f"{docking_progress['completed_pairs']} receptor-ligand pairs are "
                f"marked complete but docking_results.csv holds "
                f"{by_key['docking']['rows']} rows."
            )
    headline = {
        "best_ddg": by_key["single"]["metadata"].get("best"),
        "n_scored": by_key["mutations"]["rows"] or by_key["single"]["rows"],
        "n_ddg": by_key["single"]["rows"],
        "n_stabilizing": by_key["single"]["metadata"].get("n_stabilizing"),
        "best_affinity": by_key["docking"]["metadata"].get("best"),
        "n_docked": by_key["docking"]["rows"],
        "protocol": by_key["single"]["metadata"].get("protocol"),
        "replicates": by_key["single"]["metadata"].get("replicates"),
        "seed": by_key["docking"]["metadata"].get("seed"),
    }
    if (reu := by_key["single"]["metadata"].get("reu_to_kcal")) and headline[
        "best_ddg"
    ] is not None:
        headline["best_ddg_kcal"] = round(headline["best_ddg"] * reu, 3)
        headline["reu_to_kcal"] = reu
    return {
        "dir": str(run_dir),
        "name": run_dir.name,
        "sections": sections,
        "headline": headline,
        "artifacts": _artifacts(run_dir, allowed),
        "active": active,
        "is_run": any(
            s["status"] in ("valid", "incomplete", "empty") for s in sections
        ),
    }


# --------------------------------------------------------------- CSV paging
def read_csv_page(
    path: Path,
    *,
    offset: int = 0,
    limit: int = 100,
    sort: str | None = None,
    desc: bool = False,
) -> dict[str, Any]:
    """One page of a CSV as ``{columns, rows, total, …}``.

    Sorting happens server-side for files up to :data:`MAX_SORT_ROWS` rows;
    beyond that the page is returned in file order with ``sorted: False`` and a
    note, rather than loading an unbounded file to sort it.
    """
    path = Path(path)
    limit = max(1, min(int(limit), MAX_PAGE))
    offset = max(0, int(offset))
    header, rows = _read_all(path)
    total = len(rows)
    note = None
    dicts = _row_dicts(header, rows)
    did_sort = False
    if sort:
        if sort not in header:
            raise ValueError(f"No such column: {sort}")
        if total > MAX_SORT_ROWS:
            note = (
                f"{total:,} rows is above the {MAX_SORT_ROWS:,}-row sorting "
                "limit; showing file order."
            )
        else:
            numeric = [
                v
                for v in (_num(r.get(sort)) for r in dicts[: min(total, 1000)])
                if v is not None
            ]
            as_number = len(numeric) >= max(1, min(total, 1000) // 2)

            def key(
                row: dict[str, str | None],
            ) -> tuple[bool, float] | tuple[bool, str]:
                if as_number:
                    num = _num(row.get(sort))
                    return (num is None, num if num is not None else 0.0)
                text = row.get(sort)
                return (text is None, (text or "").lower())

            # Rows with no usable value stay at the bottom in both
            # directions, instead of leading a descending sort.
            present = [r for r in dicts if r.get(sort) not in (None, "")]
            absent = [r for r in dicts if r.get(sort) in (None, "")]
            present.sort(key=key, reverse=desc)
            dicts = present + absent
            did_sort = True
    return {
        "path": str(path),
        "name": path.name,
        "columns": header,
        "rows": dicts[offset : offset + limit],
        "total": total,
        "offset": offset,
        "limit": limit,
        "sort": sort if did_sort else None,
        "desc": bool(desc) if did_sort else False,
        "sorted": did_sort,
        "note": note,
    }
