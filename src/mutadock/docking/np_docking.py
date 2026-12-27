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
import os
import shutil
import sys
import time
from contextlib import contextmanager
from itertools import product
from pathlib import Path
from typing import Any, Optional

from tqdm import tqdm

try:
    from .exceptions import (
        ConfigError,
        DockingError,
        DockingRunError,
        LigandPreparationError,
        ReceptorPreparationError,
    )
    from .vina_helper import (
        DEFAULT_RECEPTOR_PH,
        DEFAULT_VINA_SEED,
        add_score_to_csv,
        backup,
        calculate_geometric_center,
        calculate_radius,
        dock_vina,
        prepare_ligand,
        prepare_receptor,
        read_config,
        run_autosite,
        vina_split,
    )
except ImportError:
    from exceptions import (  # type: ignore[no-redef]
        ConfigError,
        DockingError,
        DockingRunError,
        LigandPreparationError,
        ReceptorPreparationError,
    )
    from vina_helper import (  # type: ignore[no-redef]
        DEFAULT_RECEPTOR_PH,
        DEFAULT_VINA_SEED,
        add_score_to_csv,
        backup,
        calculate_geometric_center,
        calculate_radius,
        dock_vina,
        prepare_ligand,
        prepare_receptor,
        read_config,
        run_autosite,
        vina_split,
    )

# Configure logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)

# Extra padding (in Angstroms) added to the docking box beyond the binding-site
# cluster diameter (2 * radius). Keeps the box tight around the AutoSite cluster
# instead of forcing a large whole-protein search.
DEFAULT_BOX_MARGIN = 8.0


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


def np_docking() -> None:
    """Run batch receptor–ligand docking over all combinations from text files.

    Reads receptor and ligand paths from text files, prepares PDBQT inputs,
    runs AutoDock Vina for each combination, and appends scores to a CSV.
    Skips already-completed pairs unless ``--ignore_existing`` is set.
    CLI entry point for ``md_dock``.
    """
    start_time = time.time()
    (
        receptors,
        ligands,
        config,
        autosite,
        quiet,
        completed_name,
        ignore_existing,
        output_dir_arg,
        no_report,
        seed_arg,
        ph,
        keep_heterogens,
    ) = prepare_inputs()

    center: Optional[list[float]] = None
    box_size: Optional[list[float]] = None
    exhaustiveness: int = 32
    n_poses: int = 20
    n_poses_write: int = 5
    overwrite: bool = True
    seed: int = DEFAULT_VINA_SEED
    use_autosite_binary: bool = False

    if config is not None:
        try:
            (
                center,
                box_size,
                exhaustiveness,
                n_poses,
                n_poses_write,
                overwrite,
                seed,
            ) = read_config(config)
        except ConfigError as e:
            sys.exit(f"Error while reading the config file {config}\nError: {e}")

    # An explicit --seed wins over a config file, but never silently: this
    # codebase has already been burned once by -a quietly overriding -c.
    if seed_arg is not None:
        if config is not None and seed_arg != seed:
            logger.info(
                "--seed %d overrides 'seed = %d' from %s", seed_arg, seed, config
            )
        seed = seed_arg
    logger.info("Vina seed for this run: %d", seed)
    if seed == 0:
        logger.warning(
            "seed=0 means Vina picks a random seed -- this run will NOT be "
            "reproducible."
        )

    if autosite is not None:
        # -a used to override -c silently, so a run could be configured with an
        # explicit box and still be docked somewhere else entirely with no notice
        # in the output. Refuse the ambiguity instead of picking one.
        if config is not None:
            sys.exit(
                "Error: both -c/--config and -a/--autosite were given, and they "
                "define different search boxes.\n"
                f"  config  {config} -> center {center}, size {box_size}\n"
                f"  autosite {autosite}\n"
                "Pass exactly one. (-a derives the box from an AutoSite cluster "
                "PDB; -c states it explicitly.)"
            )
        try:
            center = list(calculate_geometric_center(autosite))
            radius = calculate_radius(autosite)
            box_dim = radius * 2 + DEFAULT_BOX_MARGIN
            box_size = [box_dim, box_dim, box_dim]
            if not quiet:
                logger.info(
                    f"Box from AutoSite file {autosite}: center {[round(v, 3) for v in center]}, "
                    f"size {round(box_dim, 3)} (radius {round(radius, 3)} + margin "
                    f"{DEFAULT_BOX_MARGIN})"
                )
        except Exception as e:
            sys.exit(
                f"Error while calculating the geometric center of the autosite file {autosite}\nError: {e}"
            )

    if config is None and autosite is None and center is None:
        if shutil.which("autosite") is not None:
            use_autosite_binary = True
            if not quiet:
                logger.info(
                    "autosite binary found. Will run autosite per receptor to determine the binding site."
                )
        else:
            sys.exit(
                "Error: No config file, autosite PDB, or center coordinates provided, "
                "and the autosite binary was not found on PATH.\n"
                "Please provide one of:\n"
                "  -c CONFIG     Vina configuration file with center_x/y/z\n"
                "  -a AUTOSITE   AutoSite-generated cluster PDB file\n"
                "  Or ensure the autosite binary is available on PATH."
            )

    try:
        with open(completed_name) as f:
            completed = f.readlines()
            completed = [x.replace("\n", "") for x in completed]
    except FileNotFoundError:
        completed = []

    if ignore_existing:
        completed = []

    combinations = list(product(receptors, ligands))

    combinations = [x for x in combinations if str(x) not in completed]

    if not quiet and not ignore_existing:
        logger.info(
            f"Found {len(completed)} completed receptor-ligand combinations. {len(combinations)} combinations to be docked."
        )

    # Maps prepared_receptor path -> (center, box_size) on success, None on failure.
    autosite_cache: dict[str, Optional[tuple[list[float], list[float]]]] = {}

    output_dir = None
    for combination in tqdm(combinations):
        receptor = combination[0]
        ligand = combination[1]
        prepared_receptor = str(Path(receptor).with_suffix(".pdbqt"))

        if ligand.endswith(".sdf"):
            prepared_ligand = f"{ligand.removesuffix('.sdf')}.pdbqt"
        elif ligand.endswith(".mol2"):
            prepared_ligand = f"{ligand.removesuffix('.mol2')}.pdbqt"
        elif ligand.endswith(".pdbqt"):
            prepared_ligand = ligand
        else:
            logger.error(f"Unsupported ligand format for {ligand}, skipping.")
            continue

        if not quiet:
            logger.info(f"Docking the receptor {receptor} to the ligand {ligand}")
        receptor_path = Path(receptor).resolve()
        ligand_path = Path(ligand).resolve()

        # Docking results go to --output-dir when given, otherwise to a per-
        # receptor "out" folder (unchanged default).  Prepared PDBQT and
        # AutoSite caches always stay next to their inputs.
        if output_dir_arg is not None:
            output_dir = output_dir_arg
        else:
            output_dir = receptor_path.parent / "out"
        output_dir.mkdir(parents=True, exist_ok=True)

        # Two distinct artifacts with honest extensions: the raw multi-pose
        # Vina output is PDBQT; the extracted best pose is SDF.
        stem = f"{receptor_path.stem}_{ligand_path.stem}_out"
        out_pdbqt = str(output_dir / f"{stem}.pdbqt")
        out_sdf = str(output_dir / f"{stem}.sdf")
        log_file = str(output_dir / f"{receptor_path.stem}_{ligand_path.stem}_log.txt")
        csv_file = str(output_dir / "docking_results.csv")

        backup(out_pdbqt)
        backup(out_sdf)
        backup(log_file)

        loop_center = center
        loop_box_size = box_size

        try:
            if not quiet:
                logger.info(f"Docking for {ligand} with {receptor}")
            if not quiet:
                logger.info("Press Ctrl+D to skip this receptor-ligand combination.")
            if not Path(prepared_receptor).exists() or ignore_existing:
                if not quiet:
                    logger.info(f"Preparing receptor {receptor}")
                try:
                    with suppress_stdout():
                        prepare_receptor(
                            input_pdb=receptor,
                            output_pdbqt=prepared_receptor,
                            ph=ph,
                            keep_heterogens=keep_heterogens,
                        )
                except ReceptorPreparationError as e:
                    logger.error(
                        f"Error while preparing receptor {receptor}\nError: {e}\nSkipping this receptor-ligand combination."
                    )
                    continue

            if use_autosite_binary:
                if prepared_receptor in autosite_cache:
                    cached = autosite_cache[prepared_receptor]
                    if cached is None:
                        continue
                    loop_center, loop_box_size = cached
                else:
                    receptor_pdbqt_path = Path(prepared_receptor)
                    autosite_out_dir = (
                        receptor_pdbqt_path.parent
                        / f"{receptor_pdbqt_path.stem}_autosite_out"
                    )
                    cluster_pdb = (
                        autosite_out_dir / f"{receptor_pdbqt_path.stem}_cl_001.pdb"
                    )

                    if not cluster_pdb.exists() or ignore_existing:
                        if autosite_out_dir.exists():
                            shutil.rmtree(autosite_out_dir)
                        if not quiet:
                            logger.info(f"Running autosite on {prepared_receptor}")
                        try:
                            cluster_pdb = Path(run_autosite(prepared_receptor))
                        except DockingRunError as e:
                            logger.error(
                                f"autosite failed for {receptor}\nError: {e}\nSkipping this receptor-ligand combination."
                            )
                            autosite_cache[prepared_receptor] = None
                            continue
                    elif not quiet:
                        logger.info(f"Reusing existing AutoSite output: {cluster_pdb}")

                    try:
                        loop_center = list(calculate_geometric_center(str(cluster_pdb)))
                        print(f"Calculated box center: {loop_center}")
                        radius = calculate_radius(str(cluster_pdb))
                        box_dim = radius * 2 + DEFAULT_BOX_MARGIN
                        print(f"Calculated box size: {box_dim} (radius: {radius})")
                        loop_box_size = [box_dim, box_dim, box_dim]
                        autosite_cache[prepared_receptor] = (loop_center, loop_box_size)
                    except Exception as e:
                        logger.error(
                            f"Failed to calculate binding site from {cluster_pdb}\nError: {e}\nSkipping this receptor-ligand combination."
                        )
                        autosite_cache[prepared_receptor] = None
                        continue

                    config_path = (
                        receptor_pdbqt_path.parent
                        / f"{receptor_pdbqt_path.stem}_autosite.conf"
                    )
                    with open(config_path, "w") as cfg:
                        cfg.write(f"center_x = {loop_center[0]}\n")
                        cfg.write(f"center_y = {loop_center[1]}\n")
                        cfg.write(f"center_z = {loop_center[2]}\n")
                        cfg.write(f"size_x = {loop_box_size[0]}\n")
                        cfg.write(f"size_y = {loop_box_size[1]}\n")
                        cfg.write(f"size_z = {loop_box_size[2]}\n")
                        cfg.write(f"exhaustiveness = {exhaustiveness}\n")
                        cfg.write(f"n_poses = {n_poses}\n")
                        cfg.write(f"n_poses_write = {n_poses_write}\n")
                        cfg.write(f"overwrite = {overwrite}\n")
                        cfg.write(f"seed = {seed}\n")
                    if not quiet:
                        logger.info(f"Wrote AutoSite config: {config_path}")

            if not Path(prepared_ligand).exists() or ignore_existing:
                if not quiet:
                    logger.info(f"Preparing ligand {ligand}")
                try:
                    with suppress_stdout():
                        prepare_ligand(in_file=ligand, out_file=prepared_ligand)
                except LigandPreparationError as e:
                    logger.error(
                        f"Error while preparing ligand {ligand}\nError: {e}\nSkipping this receptor-ligand combination."
                    )
                    continue

            if not quiet:
                logger.info("Starting docking")
            try:
                with suppress_stdout():
                    dock_vina(
                        prepared_receptor,
                        prepared_ligand,
                        out_pdbqt,
                        log_file,
                        center=loop_center,
                        box_size=loop_box_size,
                        exhaustiveness=exhaustiveness,
                        n_poses=n_poses,
                        n_poses_write=n_poses_write,
                        overwrite=overwrite,
                        seed=seed,
                    )
            except DockingRunError as e:
                logger.error(
                    f"Error while docking {ligand} to {receptor}\nError: {e}\nSkipping this receptor-ligand combination."
                )
                continue
            if not quiet:
                logger.info("Docking Completed, writing log file")

            if not quiet:
                logger.info("Extracting best pose after docking")
            # A pose file Vina wrote but that carries no parseable VINA RESULT
            # line, or that meeko cannot convert, used to escape the loop as an
            # unhandled traceback and abandon every remaining pair -- an
            # overnight screen could die on pair 7 and lose the other 493.
            try:
                with suppress_stdout():
                    score, _ = vina_split(input_file=out_pdbqt, output_file=out_sdf)
            except (DockingError, RuntimeError, OSError, ValueError) as e:
                logger.error(
                    f"Error while extracting the best pose from {out_pdbqt}\n"
                    f"Error: {e}\nSkipping this receptor-ligand combination."
                )
                continue
            if not quiet:
                logger.info("Adding affinity to CSV")
            try:
                # Record the box THIS pair was docked in. loop_center/loop_box_size
                # can differ per receptor (per-receptor AutoSite branch above), and
                # affinities from different boxes are not comparable -- so the box
                # must travel with the score, not be assumed constant.
                add_score_to_csv(
                    out_sdf,
                    csv_file,
                    score,
                    center=loop_center,
                    box_size=loop_box_size,
                    exhaustiveness=exhaustiveness,
                    seed=seed,
                )
            except DockingError as e:
                # Do NOT mark this pair complete: its affinity never reached
                # the CSV, and marking it would make the next --resume skip it,
                # losing the number permanently and leaving the CSV short a row
                # with nothing to say so.
                logger.error(
                    f"Error while adding affinity to CSV file {csv_file}\n"
                    f"Error: {e}\nLeaving this pair unmarked so a resumed run "
                    f"redocks it."
                )
                continue

            with open(completed_name, "a+") as file:
                file.write(f"{combination}\n")

            if not quiet:
                logger.info(
                    f"Docking completed, log file is {log_file}, best pose is {out_sdf}, docking affinity is {score}. \n"
                )

        except EOFError:
            continue

    if output_dir is not None:
        logger.info(f"All Outputs are saved in the folder: {output_dir}")

    # Auto-generate the HTML + PPTX report from the docking results (and any
    # mutation outputs sharing the same directory).  Best-effort: a report
    # failure never fails the docking run.  ``output_dir`` is the directory that
    # received docking_results.csv (the --output-dir when given, else the last
    # receptor's out/ folder).
    if not no_report and output_dir is not None:
        if not quiet:
            logger.info("Generating report (report.html + report.pptx)")
        try:
            from mutadock.report.report import generate_report

            written = generate_report(str(output_dir), quiet=quiet)
            for fmt, path in written.items():
                logger.info(f"{fmt.upper()} report written: {path}")
        except Exception as e:
            logger.warning(
                f"Report generation failed (docking outputs are unaffected): {e}"
            )

    end_time = time.time()
    elapsed_time = (end_time - start_time) / 60
    logger.info(f"Completed in {elapsed_time:.2f} minutes!")


def build_parser() -> argparse.ArgumentParser:
    """Build the ``md_dock`` argument parser (also used by ``md_gui``)."""
    parser = argparse.ArgumentParser(
        prog="np_dock",
        description=None,
        epilog="Part of mutadock library. Written by Naisarg Patel (https://github.com/naisarg14)",
    )
    parser.add_argument(
        "-r", "--receptor_txt", help="Text File with all receptors", metavar="RECEPTOR"
    )
    parser.add_argument(
        "-l", "--ligand_txt", help="Text File with all ligands", metavar="LIGAND"
    )
    parser.add_argument(
        "-c",
        "--config",
        default=None,
        help="Text File with all Vina Configuration Settings",
        metavar="CONFIG",
    )
    parser.add_argument(
        "-a",
        "--autosite",
        default=None,
        help="PDB generated by autosite for binding site of protein.",
        metavar="AUTOSITE",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="output_dir",
        default=None,
        help="Directory for docking outputs (poses, logs, docking_results.csv, "
        "completed.txt). Default: an 'out' folder next to each receptor. "
        "Prepared PDBQT and AutoSite caches always stay next to their inputs.",
        metavar="DIR",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Run the Docking in quiet mode (default: False).",
    )
    parser.add_argument(
        "-i",
        "--ignore_existing",
        action="store_true",
        help="Run the Docking while ignoring existing files. All dockings will be performed again. (default: False).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help=f"Vina RNG seed applied to EVERY docking in this run "
        f"(default: {DEFAULT_VINA_SEED}). Overrides 'seed =' in a config file. "
        f"Change it to produce an independent replicate of the whole pipeline; "
        f"0 means 'random seed', which is not reproducible.",
    )
    parser.add_argument(
        "--ph",
        type=float,
        default=DEFAULT_RECEPTOR_PH,
        metavar="PH",
        help=f"pH used to assign receptor protonation states during "
        f"preparation (default: {DEFAULT_RECEPTOR_PH}). Outcome-relevant for "
        f"ionisable pocket residues, histidine above all.",
    )
    parser.add_argument(
        "--keep-heterogens",
        dest="keep_heterogens",
        action="store_true",
        help="Keep waters, ions, cofactors and any co-crystallised ligand in "
        "the receptor. They are removed by default; keeping a bound ligand "
        "leaves it blocking the pocket being docked into.",
    )
    parser.add_argument(
        "--no-report",
        dest="no_report",
        action="store_true",
        help="Skip auto-generating the HTML + PPTX report after docking "
        "(Default: generate report.html and report.pptx).",
    )
    return parser


def prepare_inputs() -> tuple[
    list[str],
    list[str],
    Optional[str],
    Optional[str],
    bool,
    str,
    bool,
    Optional[Path],
    bool,
    Optional[int],
    float,
    bool,
]:
    """Parse CLI arguments for ``md_dock``.

    Returns:
        ``(receptors, ligands, config, autosite, quiet, completed_name,
        ignore_existing, output_dir, no_report, seed, ph, keep_heterogens)``
        where *receptors* and
        *ligands* are lists of absolute file paths read from the provided text
        files, *output_dir* is the resolved ``--output-dir`` (``None`` if not
        given), *no_report* skips report generation when ``True``, *seed* is
        the explicit ``--seed`` value or ``None`` when the user did not pass one
        (so the caller can tell "not given" from "given the default", and let a
        config file's ``seed`` stand), *ph* is the receptor-preparation pH and
        *keep_heterogens* retains waters/ligands/cofactors in the receptor.

    Note:
        This positional tuple has had to be widened in lockstep with its
        caller and four test call sites every time an option was added; it
        would be better as a dataclass.
    """
    parser = build_parser()

    args = parser.parse_args()

    receptor_txt = args.receptor_txt
    ligand_txt = args.ligand_txt
    config = args.config

    logger.info(f"Receptor file: {receptor_txt}")
    logger.info(f"Ligands file: {ligand_txt}")
    logger.info(f"Config file: {config}")
    for f in [receptor_txt, ligand_txt]:
        if f is None:
            sys.exit("Error: Required Input Files not provided.")
        if not Path(f).exists():
            logger.error(f"{f} not found or cannot be opened.")
    try:
        with open(receptor_txt) as rec:
            receptors = rec.readlines()
    except OSError as err:
        sys.exit(f"Error reading the file {receptor_txt}: {err}")
    try:
        with open(ligand_txt) as lig:
            ligands = lig.readlines()
    except OSError as err:
        sys.exit(f"Error reading the file {ligand_txt}: {err}")

    for i in range(len(receptors)):
        receptors[i] = receptors[i].strip()
        if not Path(receptors[i]).is_absolute():
            receptors[i] = str(Path.cwd() / receptors[i])
    for i in range(len(ligands)):
        ligands[i] = ligands[i].strip()
        if not Path(ligands[i]).is_absolute():
            ligands[i] = str(Path.cwd() / ligands[i])

    rec_path = Path(receptor_txt).resolve()
    lig_path = Path(ligand_txt).resolve()
    completed_file_name = f"{rec_path.stem}_{lig_path.stem}_completed.txt"

    if args.output_dir:
        output_dir = Path(args.output_dir).expanduser().resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        completed_name = str(output_dir / completed_file_name)
    else:
        output_dir = None
        completed_name = str(rec_path.parent / completed_file_name)

    return (
        receptors,
        ligands,
        config,
        args.autosite,
        args.quiet,
        completed_name,
        args.ignore_existing,
        output_dir,
        args.no_report,
        args.seed,
        args.ph,
        args.keep_heterogens,
    )


if __name__ == "__main__":
    np_docking()
