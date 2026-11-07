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


import argparse
import logging
import math
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Optional

try:
    from .csv_generator import generate_csv
    from .csv_sort import sort_csv
    from .ddg_calc import calc_ddg
    from .ddg_calc_double import calc_double_ddg
    from .ddg_calc_double import get_mut_csv as _double_mut_csv
    from .ddg_calc_triple import calc_triple_ddg
    from .ddg_calc_triple import get_mut_csv as _triple_mut_csv
    from .exceptions import MutationError
    from .generate_mutants import (
        generate_double_mutation,
        generate_single_mutation,
        generate_triple_mutation,
    )
    from .helpers import (
        add_ddg_protocol_args,
        backup,
        clean_pdb,
        convert_cif_pdb,
        fetch_pdb,
        file_info,
        resolve_ddg_params,
        structure_warnings,
    )
except ImportError:
    src_dir = Path(__file__).resolve().parents[2]
    if str(src_dir) not in sys.path:
        sys.path.insert(0, str(src_dir))

    from mutadock.mutation.csv_generator import generate_csv
    from mutadock.mutation.csv_sort import sort_csv
    from mutadock.mutation.ddg_calc import calc_ddg
    from mutadock.mutation.ddg_calc_double import calc_double_ddg
    from mutadock.mutation.ddg_calc_double import get_mut_csv as _double_mut_csv
    from mutadock.mutation.ddg_calc_triple import calc_triple_ddg
    from mutadock.mutation.ddg_calc_triple import get_mut_csv as _triple_mut_csv
    from mutadock.mutation.exceptions import MutationError
    from mutadock.mutation.generate_mutants import (
        generate_double_mutation,
        generate_single_mutation,
        generate_triple_mutation,
    )
    from mutadock.mutation.helpers import (
        add_ddg_protocol_args,
        backup,
        clean_pdb,
        convert_cif_pdb,
        fetch_pdb,
        file_info,
        resolve_ddg_params,
        structure_warnings,
    )

# Configure logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)


@contextmanager
def suppress_stdout() -> Any:
    """Context manager that redirects stdout to /dev/null for the duration."""
    with open(os.devnull, "w") as devnull:
        old_stdout = sys.stdout
        sys.stdout = devnull
        try:
            yield
        finally:
            sys.stdout = old_stdout


def _expected_double_lines(single_csv: str, num: int) -> int:
    """Line count (header + one row per combination) a *complete* double-ddG CSV
    must have for the given inputs.

    Mirrors ``calc_double_ddg`` exactly: it pairs the top-``num`` single-mutation
    rows via ``combinations(_, 2)``, writing one row per pair plus a header. The
    row source is read with the *same* ``get_mut_csv`` the calculation uses, so
    the expected count can never drift from what is actually written. Returns
    ``-1`` when the single CSV cannot be read, so the caller's equality check
    fails safe (recompute rather than wrongly skip an incomplete file).
    """
    try:
        k = len(_double_mut_csv(single_csv, int(num)))
    except (OSError, KeyError):
        return -1
    return math.comb(k, 2) + 1


def _expected_triple_lines(double_csv: str, num: int) -> int:
    """Line count (header + one row per combination) a *complete* triple-ddG CSV
    must have for the given inputs.

    Mirrors ``calc_triple_ddg`` exactly: it extracts the unique single mutations
    from the top-``num`` double rows and combines them via ``combinations(_, 3)``.
    Uses the *same* ``get_mut_csv`` the calculation uses. Returns ``-1`` when the
    double CSV cannot be read, so the caller fails safe (recompute).
    """
    try:
        m = len(_triple_mut_csv(double_csv, int(num)))
    except (OSError, KeyError):
        return -1
    return math.comb(m, 3) + 1


def np_mutation() -> None:
    """Run the full single/double/triple mutation workflow for a PDB file.

    Orchestrates: PDB cleaning → mutation CSV → ddG calculation → sorting →
    double/triple ddG → mutant PDB generation.  All intermediate files are
    written to ``--output-dir`` when given, otherwise to the same directory as
    the input PDB.  CLI entry point for ``md_mutate``.
    """
    start_time = time.time()
    (
        full_pdb_path,
        num_double_ddg,
        num_single_mut,
        num_double_mut,
        num_triple_ddg,
        num_triple_mut,
        append,
        quiet,
        output_dir,
        no_report,
        ddg_params,
    ) = get_inputs()

    # Resolve the output directory once.  Every output path below derives from
    # ``full_pdb_path`` (via the converted/cleaned PDB), so redirecting those two
    # files into ``out_dir`` cascades to the CSVs, mutant PDBs, mutation folder,
    # and mutants.txt.  Default: alongside the input file (unchanged behavior).
    if output_dir:
        out_dir = Path(output_dir).expanduser().resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        out_dir = Path(full_pdb_path).parent

    # Convert CIF input to PDB up front.  The rest of the pipeline (clean_pdb,
    # BioPython PDBParser, PyRosetta) only understands PDB, so a .cif must be
    # converted here rather than text-cleaned as if it were already PDB.
    if Path(full_pdb_path).suffix.lower() == ".cif":
        if not quiet:
            logger.info(f"Converting CIF file {full_pdb_path} to PDB format.")
        converted_pdb = str(out_dir / f"{Path(full_pdb_path).stem}.pdb")
        # Preserve any pre-existing <stem>.pdb rather than silently overwriting it.
        backup(converted_pdb)
        with suppress_stdout():
            convert_cif_pdb(full_pdb_path, converted_pdb)
        full_pdb_path = converted_pdb

    # Warn about structural features that affect residue numbering.  Run on the
    # original file: clean_pdb drops MODEL records, so multi-model ensembles must
    # be detected here, before cleaning.
    for warning in structure_warnings(full_pdb_path):
        logger.warning(warning)

    # Clean the PDB file
    if not quiet:
        logger.info(f"Cleaning the input file {full_pdb_path}")
    cleaned_pdb = str(out_dir / f"{Path(full_pdb_path).stem}_clean.pdb")
    with suppress_stdout():
        clean_pdb(full_pdb_path, cleaned_pdb)
    if not quiet:
        logger.info(f"PDB file cleaned successfully and saved as {cleaned_pdb}.")

    full_pdb_path = cleaned_pdb
    base_name = str(
        Path(full_pdb_path).parent / Path(full_pdb_path).stem.removesuffix("_clean")
    )

    # Generates possible mutations
    if not quiet:
        logger.info(f"Generating mutations list for {full_pdb_path}")
    out_all = f"{base_name}_mutations_all.csv"
    out_op = f"{base_name}_mutations.csv"
    mut_length = 0
    if file_info(out_all)[0] and file_info(out_op)[0] and append:
        mut_length = file_info(out_op)[1]
        mut_out = out_op
        if not quiet:
            logger.info("Files already exist, skipping generation of mutations list.")
    else:
        with suppress_stdout():
            mut_out, _ = generate_csv(full_pdb_path, out_all=out_all, out_op=out_op)
        if not quiet:
            logger.info(
                f"CSV for mutations generated successfully and saved as {mut_out}."
            )

    # Calculate ddG for the generated mutants
    if not quiet:
        logger.info(f"Calculating ddG values for for {mut_out}")
    out_file = f"{base_name}_ddG.csv"
    if file_info(out_file)[0] and append and file_info(out_file)[1] == mut_length:
        ddg_out = out_file
        if not quiet:
            logger.info("File already exists, skipping calculation of ddG values.")
    else:
        with suppress_stdout():
            # resume=append: if an earlier run was interrupted partway, keep the
            # ΔΔG rows already computed and finish only the missing mutations
            # (per-item checkpoint) instead of recomputing the whole file.
            ddg_out = calc_ddg(
                full_pdb_path,
                mut_out,
                out_file=out_file,
                resume=append,
                **ddg_params,
            )
        if not quiet:
            logger.info(
                f"ddG values for mutations calculated successfully and saved as {ddg_out}."
            )

    # Sorting the ddG values in descending order
    if not quiet:
        logger.info("Sorting the Single ddG values.")
    out_file = f"{ddg_out.removesuffix('.csv')}_sorted.csv"
    if file_info(out_file)[0] and append and file_info(out_file)[1] == mut_length:
        ddg_out_sort = out_file
        if not quiet:
            logger.info("File already exists, skipping sorting of ddG values.")
    else:
        with suppress_stdout():
            ddg_out_sort = sort_csv(ddg_out, out_file=out_file, col_num=8)
        if not quiet:
            logger.info(f"ddG values are sorted and stored as {ddg_out_sort}.")

    # Calculate Double ddG for the generated mutants
    if not quiet:
        logger.info(f"Calculating Double ddG values for {ddg_out_sort}.")
    out_csv = f"{base_name}_double_ddg.csv"
    if (
        file_info(out_csv)[0]
        and append
        and file_info(out_csv)[1]
        == _expected_double_lines(ddg_out_sort, num_double_ddg)
    ):
        double_ddg_out = out_csv
        if not quiet:
            logger.info(
                "File already exists, skipping calculation of double ddG values."
            )
    else:
        with suppress_stdout():
            double_ddg_out = calc_double_ddg(
                full_pdb_path,
                out_csv=out_csv,
                single_csv=ddg_out_sort,
                total=num_double_ddg,
                resume=append,
                **ddg_params,
            )
        if not quiet:
            logger.info(
                f"Double ddG values for mutations calculated successfully and saved as {double_ddg_out}."
            )

    # Sorting the ddG values in descending order
    if not quiet:
        logger.info("Sorting the Double ddG values.")
    out_file = f"{double_ddg_out.removesuffix('.csv')}_sorted.csv"
    if (
        file_info(out_file)[0]
        and append
        and file_info(out_file)[1]
        == _expected_double_lines(ddg_out_sort, num_double_ddg)
    ):
        double_ddg_out_sort = out_file
        if not quiet:
            logger.info("File already exists, skipping sorting of double ddG values.")
    else:
        with suppress_stdout():
            double_ddg_out_sort = sort_csv(
                double_ddg_out, out_file=out_file, col_num=11
            )
        if not quiet:
            logger.info(
                f"Double ddG values are sorted and stored as {double_ddg_out_sort}."
            )

    # Calculate Triple ddG for the generated mutants
    if not quiet:
        logger.info(f"Calculating Triple ddG values for {double_ddg_out_sort}")
    # calc_triple_ddg derives its default output name from the *_clean* PDB
    # stem (unlike the double step, which uses base_name), so build the same
    # name here and pass it explicitly — otherwise the skip check below would
    # look for a file the calculation never writes and never resume.
    out_csv = f"{full_pdb_path.removesuffix('.pdb')}_triple_ddg.csv"
    if (
        file_info(out_csv)[0]
        and append
        and file_info(out_csv)[1]
        == _expected_triple_lines(double_ddg_out_sort, num_triple_ddg)
    ):
        triple_ddg_out = out_csv
        if not quiet:
            logger.info(
                "File already exists, skipping calculation of triple ddG values."
            )
    else:
        with suppress_stdout():
            triple_ddg_out = calc_triple_ddg(
                pdb_file=full_pdb_path,
                double_csv=double_ddg_out_sort,
                out_csv=out_csv,
                total=num_triple_ddg,
                resume=append,
                **ddg_params,
            )
        if not quiet:
            logger.info(
                f"Triple ddG values for mutations calculated successfully and saved as {triple_ddg_out}."
            )

    # Sorting the Triple ddG values in descending order
    if not quiet:
        logger.info("Sorting the Triple ddG values.")
    out_file = f"{triple_ddg_out.removesuffix('.csv')}_sorted.csv"
    if (
        file_info(out_file)[0]
        and append
        and file_info(out_file)[1]
        == _expected_triple_lines(double_ddg_out_sort, num_triple_ddg)
    ):
        triple_ddg_out_sort = out_file
        if not quiet:
            logger.info("File already exists, skipping sorting of triple ddG values.")
    else:
        with suppress_stdout():
            triple_ddg_out_sort = sort_csv(
                triple_ddg_out, out_file=out_file, col_num=11
            )
        if not quiet:
            logger.info(
                f"Triple ddG values are sorted and stored as {triple_ddg_out_sort}"
            )

    # Generate mutants and put them in a folder and csv with names for easy docking
    if not quiet:
        logger.info(f"Generating mutants for {ddg_out_sort}")
    backup(f"{base_name}_mutants.txt")
    mut_folder = f"mutation_{Path(base_name).stem}"
    with suppress_stdout():
        out_folder = generate_single_mutation(
            full_pdb_path,
            ddg_out_sort,
            total=num_single_mut,
            folder=mut_folder,
            text_file=f"{base_name}_mutants.txt",
        )
    if not quiet:
        logger.info(f"Generated single mutations PDB in {out_folder}")

    if not quiet:
        logger.info(f"Generating mutants for {double_ddg_out_sort}")
    with suppress_stdout():
        out_folder = generate_double_mutation(
            full_pdb_path,
            double_ddg_out_sort,
            total=num_double_mut,
            folder=mut_folder,
            text_file=f"{base_name}_mutants.txt",
        )
    if not quiet:
        logger.info(f"Generated double mutations PDB in {out_folder}")

    if not quiet:
        logger.info(f"Generating mutants for {triple_ddg_out_sort}")
    with suppress_stdout():
        out_folder = generate_triple_mutation(
            full_pdb_path,
            triple_ddg_out_sort,
            total=num_triple_mut,
            folder=mut_folder,
            text_file=f"{base_name}_mutants.txt",
        )
    if not quiet:
        logger.info(f"Generated triple mutations PDB in {out_folder}")

    # Auto-generate the HTML + PPTX report from everything just written.  Report
    # failures must never fail the run, so this is best-effort.
    if not no_report:
        if not quiet:
            logger.info("Generating report (report.html + report.pptx)")
        try:
            from mutadock.report.report import generate_report

            written = generate_report(str(out_dir), quiet=quiet)
            for fmt, path in written.items():
                logger.info(f"{fmt.upper()} report written: {path}")
        except Exception as e:
            logger.warning(
                f"Report generation failed (run outputs are unaffected): {e}"
            )

    end_time = time.time()
    elapsed_time = (end_time - start_time) / 60
    logger.info(f"Completed in {elapsed_time:.2f} minutes!")


def build_parser() -> argparse.ArgumentParser:
    """Build the ``md_mutate`` argument parser (also used by ``md_gui``)."""
    parser = argparse.ArgumentParser(
        prog="np_mutation",
        description=None,
        epilog="Part of mutadock library. Written by Naisarg Patel (https://github.com/naisarg14)",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "-i",
        "--input",
        help="PDB/CIF file for predicting and generating mutations",
        metavar="PDB",
    )
    source.add_argument(
        "--pdb-id",
        dest="pdb_id",
        help="4-character RCSB PDB ID to fetch instead of -i (e.g. 4QJR)",
        metavar="ID",
    )
    parser.add_argument(
        "-s",
        "--double",
        help="Number of Compounds for Double ddG (Default: 100)",
        metavar="D",
        type=int,
        default=100,
    )
    parser.add_argument(
        "-t",
        "--triple",
        help="Number of Compounds for Triple ddG (Default: 40)",
        metavar="T",
        type=int,
        default=40,
    )
    parser.add_argument(
        "-S",
        "--spm",
        help="Number of Compounds for Single Point Mutations (Default: 15)",
        metavar="SM",
        type=int,
        default=15,
    )
    parser.add_argument(
        "-D",
        "--dpm",
        help="Number of Compounds for Double Point Mutations (Default: 15)",
        metavar="DM",
        type=int,
        default=15,
    )
    parser.add_argument(
        "-T",
        "--tpm",
        help="Number of Compounds for Triple Point Mutations (Default: 15)",
        metavar="TM",
        type=int,
        default=15,
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="output_dir",
        help="Directory to write all output files to "
        "(Default: alongside the input PDB/CIF file).",
        metavar="DIR",
        default=None,
    )
    parser.add_argument(
        "--no-append",
        dest="no_append",
        help="Regenerate all output files even if they already exist "
        "(Default: reuse existing files).",
        action="store_true",
        default=False,
    )
    parser.add_argument(
        "--no-report",
        dest="no_report",
        help="Skip auto-generating the HTML + PPTX report at the end of the run "
        "(Default: generate report.html and report.pptx).",
        action="store_true",
        default=False,
    )
    parser.add_argument(
        "--quiet",
        help="Run the Docking in quiet mode (default: False).",
        action="store_true",
        default=False,
    )
    add_ddg_protocol_args(parser)
    return parser


def get_inputs() -> (
    tuple[str, int, int, int, int, int, bool, bool, Optional[str], bool, dict]
):
    """Parse CLI arguments for ``md_mutate``.

    Returns:
        ``(pdb_path, num_double_ddg, num_single_mut, num_double_mut,
        num_triple_ddg, num_triple_mut, append, quiet, output_dir, no_report,
        ddg_params)`` where ``ddg_params`` are the resolved ΔΔG protocol kwargs.
    """
    parser = build_parser()

    args = parser.parse_args()

    if args.pdb_id:
        try:
            full_pdb_path = Path(fetch_pdb(args.pdb_id))
        except MutationError as err:
            sys.exit(str(err))
    else:
        pdb_path = Path(args.input)
        if not pdb_path.is_absolute():
            logger.info("Assuming current directory as root since path not specified.")
            full_pdb_path = Path.cwd() / args.input
        else:
            full_pdb_path = pdb_path

        if not full_pdb_path.is_file():
            sys.exit(
                "No such file found in current directory, enter full path for other directories."
            )

        if full_pdb_path.suffix not in (".pdb", ".cif"):
            sys.exit(
                "Given file is not a PDB/CIF file, input should be a .pdb or .cif file."
            )

    return (
        str(full_pdb_path),
        args.double,
        args.spm,
        args.dpm,
        args.triple,
        args.tpm,
        not args.no_append,
        args.quiet,
        args.output_dir,
        args.no_report,
        resolve_ddg_params(args),
    )


if __name__ == "__main__":
    np_mutation()
