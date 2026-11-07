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
"""Resolve MUTADOCK console scripts to their ``module:function`` targets.

The GUI never shells out to ``md_*`` executables on ``PATH``: it runs the real
console-script target through the current interpreter. Targets come from the
installed distribution's ``console_scripts`` entry points when present, and
otherwise from :data:`STATIC_ENTRY_POINTS`, which mirrors
``pyproject.toml [project.scripts]`` (a test keeps the two in sync). The
fallback matters for editable installs whose metadata predates newer tools.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.metadata as md

__all__ = [
    "STATIC_ENTRY_POINTS",
    "GUI_TOOLS",
    "resolve",
    "load_parser",
    "exec_snippet",
]

#: Mirror of ``[project.scripts]`` for the CLI tools (``md_gui``/``md_skills``
#: are listed for completeness; the GUI does not drive them).
STATIC_ENTRY_POINTS: dict[str, str] = {
    "md_mutate": "mutadock.mutation.np_mutation:np_mutation",
    "md_dock": "mutadock.docking.np_docking:np_docking",
    "md_quick": "mutadock.quick:md_quick",
    "md_vina_dock": "mutadock.docking.vina_dock:main",
    "md_csv_generator": "mutadock.mutation.csv_generator:main",
    "md_csv_sort": "mutadock.mutation.csv_sort:main",
    "md_ddg_single": "mutadock.mutation.ddg_calc:main",
    "md_ddg_double": "mutadock.mutation.ddg_calc_double:main",
    "md_ddg_triple": "mutadock.mutation.ddg_calc_triple:main",
    "md_generate_pdb": "mutadock.mutation.generate_mutant_pdb:main",
    "md_report": "mutadock.report.report:md_report",
    "md_skills": "mutadock.skills:main",
    "md_gui": "mutadock.gui.server:main",
}

#: Tools the GUI exposes, in display order.
GUI_TOOLS: tuple[str, ...] = (
    "md_quick",
    "md_mutate",
    "md_dock",
    "md_report",
    "md_csv_generator",
    "md_ddg_single",
    "md_ddg_double",
    "md_ddg_triple",
    "md_generate_pdb",
    "md_csv_sort",
    "md_vina_dock",
)


def _installed_entry_points() -> dict[str, str]:
    """``{name: "module:attr"}`` for console scripts of the installed dist."""
    try:
        eps = md.distribution("mutadock").entry_points
    except md.PackageNotFoundError:
        return {}
    return {ep.name: ep.value for ep in eps if ep.group == "console_scripts"}


def resolve(tool: str) -> tuple[str, str]:
    """Return ``(module, function)`` for *tool*.

    Raises:
        KeyError: if *tool* is not a known MUTADOCK console script.
    """
    target = _installed_entry_points().get(tool) or STATIC_ENTRY_POINTS[tool]
    module, _, func = target.partition(":")
    return module, func


def load_parser(tool: str) -> argparse.ArgumentParser:
    """Import *tool*'s module and return its ``build_parser()`` result.

    Note that some CLI modules call ``sys.exit`` at import time when an
    optional dependency is missing, so callers should catch ``BaseException``.
    """
    module, _ = resolve(tool)
    mod = importlib.import_module(module)
    return mod.build_parser()


def exec_snippet(tool: str) -> str:
    """Python ``-c`` source that runs *tool*'s real entry function.

    ``sys.argv[0]`` is set to the tool name so argparse usage/error lines read
    ``usage: md_quick ...`` rather than ``usage: -c ...``.
    """
    module, func = resolve(tool)
    return (
        f"import sys; sys.argv[0] = {tool!r}; "
        f"from {module} import {func} as _entry; sys.exit(_entry())"
    )
