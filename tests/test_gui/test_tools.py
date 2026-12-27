"""ToolRegistry: argparse-derived specs, argv building and validation."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pytest

from mutadock.gui import entrypoints
from mutadock.gui.paths import PathPolicy
from mutadock.gui.tools import ToolRegistry, display_command


@pytest.fixture(scope="module")
def reg(tmp_path_factory) -> ToolRegistry:
    wd = tmp_path_factory.mktemp("work")
    for name in (
        "prot.pdb",
        "muts.csv",
        "lig.sdf",
        "rec.txt",
        "ligs.txt",
        "receptor.pdbqt",
        "ligand.pdbqt",
    ):
        (wd / name).write_text("x\n")
    (wd / "run").mkdir()
    return ToolRegistry(PathPolicy(wd))


def wd(reg: ToolRegistry) -> Path:
    return reg.policy.workdir


VALID = {
    "md_quick": {"pdb_id": "4QJR", "mutation": "A:386:H", "ligand_file": "lig.sdf"},
    "md_mutate": {"input": "prot.pdb", "double": "10", "triple": "5"},
    "md_dock": {"receptor_txt": "rec.txt", "ligand_txt": "ligs.txt", "seed": "7"},
    "md_report": {"dir": "run", "html_only": True},
    "md_csv_generator": {"input": "prot.pdb", "positive": "out/pos.csv"},
    "md_ddg_single": {"pdb": "prot.pdb", "input": "muts.csv", "protocol": "min"},
    "md_ddg_double": {"pdb": "prot.pdb", "input": "muts.csv", "num": "5"},
    "md_ddg_triple": {"pdb": "prot.pdb", "input": "muts.csv", "num": "5"},
    "md_generate_pdb": {"input": "prot.pdb", "mutation": "A:1:GLY"},
    "md_csv_sort": {"input": "muts.csv", "d": True, "name": "position"},
    "md_vina_dock": {
        "receptor": "receptor.pdbqt",
        "ligand": "ligand.pdbqt",
        "output": "o.pdbqt",
        "center": "-1.5 2 3",
    },
}


def test_all_tools_available(reg):
    for spec in reg.public_specs():
        assert spec["available"], (spec["name"], spec["error"])
    assert set(VALID) == set(entrypoints.GUI_TOOLS)


@pytest.mark.parametrize("tool", entrypoints.GUI_TOOLS)
def test_spec_mirrors_parser(reg, tool):
    parser = entrypoints.load_parser(tool)
    actions = {
        a.dest: a
        for a in parser._actions  # noqa: SLF001
        if a.option_strings and not isinstance(a, argparse._HelpAction)  # noqa: SLF001
    }
    fields = {f["dest"]: f for f in reg.specs[tool]["fields"]}
    assert set(fields) == set(actions)
    for dest, a in actions.items():
        f = fields[dest]
        assert f["flags"] == list(a.option_strings)
        default = list(a.default) if isinstance(a.default, list | tuple) else a.default
        assert f["default"] == default
        if a.choices:
            assert f["choices"] == list(a.choices)
    groups = {tuple(g["dests"]) for g in reg.specs[tool]["groups"]}
    assert groups == {
        tuple(x.dest for x in g._group_actions)  # noqa: SLF001
        for g in parser._mutually_exclusive_groups  # noqa: SLF001
    }


@pytest.mark.parametrize("tool", entrypoints.GUI_TOOLS)
def test_valid_values_prepare_and_parse(reg, tool):
    prep = reg.prepare(tool, VALID[tool])
    assert prep.ok, prep.errors
    # The emitted argv must be accepted by the real parser.
    entrypoints.load_parser(tool).parse_args(prep.args)
    assert prep.exec_argv[:2] == [sys.executable, "-c"]
    assert prep.exec_argv[3:] == prep.args
    assert prep.display.startswith(tool + " ")


def test_paths_are_made_absolute(reg):
    prep = reg.prepare("md_mutate", VALID["md_mutate"])
    i = prep.args.index("--input")
    assert prep.args[i + 1] == str(wd(reg) / "prot.pdb")


def test_defaults_are_omitted(reg):
    prep = reg.prepare("md_mutate", {"input": "prot.pdb", "double": "100", "spm": 15})
    assert "--double" not in prep.args and "--spm" not in prep.args
    prep = reg.prepare(
        "md_ddg_single", {"pdb": "prot.pdb", "input": "muts.csv", "pack_radius": "8"}
    )
    assert "--pack-radius" not in prep.args


@pytest.mark.parametrize(
    "tool, values, field",
    [
        # mutually exclusive pair
        (
            "md_quick",
            {
                "pdb_id": "4QJR",
                "input": "prot.pdb",
                "mutation": "A:1:G",
                "ligand_code": "2244",
            },
            "input",
        ),
        # bad choice
        (
            "md_ddg_single",
            {"pdb": "prot.pdb", "input": "muts.csv", "protocol": "turbo"},
            "protocol",
        ),
        # non-integer
        ("md_mutate", {"input": "prot.pdb", "double": "abc"}, "double"),
        # missing required
        ("md_ddg_single", {"input": "muts.csv"}, "pdb"),
        # required exclusive group with nothing chosen
        ("md_quick", {"pdb_id": "4QJR", "mutation": "A:1:G"}, None),
        # post-parse rule: -m or -c
        ("md_generate_pdb", {"input": "prot.pdb"}, "mutation"),
        # post-parse rule: md_dock needs both lists
        ("md_dock", {"receptor_txt": "rec.txt"}, "ligand_txt"),
        # wrong nargs
        ("md_vina_dock", {**VALID["md_vina_dock"], "center": "1 2"}, "center"),
        # missing input file
        ("md_mutate", {"input": "nope.pdb"}, "input"),
    ],
)
def test_invalid_values_are_rejected(reg, tool, values, field):
    prep = reg.prepare(tool, values)
    assert not prep.ok
    if field:
        assert field in prep.errors, prep.errors


def test_value_starting_with_dash_uses_equals_form(reg):
    prep = reg.prepare("md_report", {"dir": "run", "title": "-h"})
    assert prep.ok, prep.errors
    assert "--title=-h" in prep.args


def test_paths_outside_roots_rejected(reg, tmp_path):
    outside = tmp_path / "x.pdb"
    outside.write_text("x")
    prep = reg.prepare("md_mutate", {"input": str(outside)})
    assert "input" in prep.errors
    prep = reg.prepare(
        "md_ddg_single",
        {"pdb": "prot.pdb", "input": "muts.csv", "output": "../../escape.csv"},
    )
    assert "output" in prep.errors


def test_bad_cwd(reg):
    prep = reg.prepare("md_report", {"dir": "run"}, cwd="/etc")
    assert "_cwd" in prep.errors


def test_unknown_tool(reg):
    assert not reg.prepare("md_nope", {}).ok


def test_cautions(reg):
    c = reg.prepare(
        "md_ddg_single", {"pdb": "prot.pdb", "input": "muts.csv", "protocol": "fast"}
    ).cautions
    assert any("screening only" in x for x in c)
    c = reg.prepare(
        "md_ddg_single",
        {"pdb": "prot.pdb", "input": "muts.csv", "protocol": "cartesian"},
    ).cautions
    assert any("replicates" in x for x in c)
    c = reg.prepare("md_mutate", VALID["md_mutate"]).cautions
    assert any("HOURS" in x and "C(10,2) = 45" in x for x in c)
    c = reg.prepare("md_dock", {**VALID["md_dock"], "seed": "0"}).cautions
    assert any("not reproducible" in x for x in c)


def test_output_targets(reg):
    w = wd(reg)
    assert reg.prepare("md_quick", VALID["md_quick"]).output == str(w / "mdquick_4QJR")
    assert reg.prepare("md_mutate", VALID["md_mutate"]).output == str(w)
    assert reg.prepare("md_report", VALID["md_report"]).output == str(
        w / "run" / "reports"
    )
    assert reg.prepare("md_csv_sort", VALID["md_csv_sort"]).output is None


def test_display_quoting():
    args = ["--input", "/mnt/c/N Drive/x.pdb"]
    assert display_command("md_mutate", args, "posix") == (
        "md_mutate --input '/mnt/c/N Drive/x.pdb'"
    )
    assert display_command("md_mutate", args, "nt") == (
        'md_mutate --input "/mnt/c/N Drive/x.pdb"'
    )


def test_unavailable_tool_is_reported(tmp_path):
    def loader(tool):
        raise SystemExit(2)  # like a CLI module's import-time sys.exit

    reg = ToolRegistry(PathPolicy(tmp_path), tools=("md_report",), parser_loader=loader)
    spec = reg.specs["md_report"]
    assert spec["available"] is False
    assert "exit status 2" in spec["error"]
    assert not reg.prepare("md_report", {}).ok


def test_unavailable_tool_quotes_the_reason_the_module_logged(tmp_path):
    """SystemExit(2) stringifies to "2", which told the user nothing.

    The CLI modules log the real explanation and the pip command right before
    exiting, so the GUI shows that instead of the bare exit code.
    """
    import logging

    def loader(tool):
        logging.getLogger("mutadock.mutation.predict_ddG").error(
            "Error with importing pyrosetta module for mutation using mutadock.\n"
            "Easiest way to fix this is to install pyrosetta:\n\n"
            "python -m pip install pyrosetta_installer\n"
            "Alternative is to install from PyRosetta's official website."
        )
        raise SystemExit(2)

    reg = ToolRegistry(PathPolicy(tmp_path), tools=("md_report",), parser_loader=loader)
    error = reg.specs["md_report"]["error"]
    assert "pyrosetta" in error
    assert "pip install pyrosetta_installer" in error
    assert "SystemExit" not in error


def test_a_real_exception_still_names_itself(tmp_path):
    def loader(tool):
        raise RuntimeError("parser blew up")

    reg = ToolRegistry(PathPolicy(tmp_path), tools=("md_report",), parser_loader=loader)
    assert reg.specs["md_report"]["error"] == "RuntimeError: parser blew up"


def test_capturing_errors_does_not_leave_a_handler_behind(tmp_path):
    import logging

    before = list(logging.getLogger().handlers)

    def loader(tool):
        raise SystemExit(2)

    ToolRegistry(PathPolicy(tmp_path), tools=("md_report",), parser_loader=loader)
    assert list(logging.getLogger().handlers) == before
