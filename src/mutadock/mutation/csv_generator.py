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
import csv
import logging
import sys
from pathlib import Path
from typing import Optional

from .Amino import get_dict
from .exceptions import CSVGenerationError, MutationError, PDBFileError
from .helpers import backup, convert_cif_pdb, resolve_matrix

# Configure logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(name)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)

try:
    from Bio.PDB import PDBParser
except ImportError:
    msg = "Error with importing biopython module for mutation using mutadock.\n"
    msg += "Easiest way to fix this is to install biopython using the following command:\n\n"
    msg += "python -m pip install biopython\n"
    msg += "If you already have biopython installed, please check the installation.\n"
    msg += "If the problem persists, please create a github issue or contact developer at naisarg.patel14@hotmail.com"
    logger.error(msg)
    sys.exit(2)


def main() -> None:
    """CLI entry point for ``md_csv_generator``."""
    pdb_file, out_op, out_all, matrix, matrix_file = get_inputs()
    generate_csv(pdb_file, out_all, out_op, matrix=matrix, matrix_file=matrix_file)


def generate_csv(
    pdb_file: str,
    out_all: Optional[str] = None,
    out_op: Optional[str] = None,
    matrix: str = "PAM250",
    matrix_file: Optional[str] = None,
) -> tuple[str, str]:
    """Generate mutation CSV files for all possible substitutions in a structure.

    Accepts ``.pdb`` or ``.cif``.  A CIF input is converted to PDB first (the
    underlying parser is PDB-only), and every derived path -- the default
    output names and the ``pdb`` column -- refers to the converted file, so the
    CSV stays usable as input for the ddG calculators.

    Args:
        pdb_file: Path to the structure file (``.pdb`` or ``.cif``).
        out_all: Output path for the full mutations CSV (all prProb values).
        out_op: Output path for the filtered CSV (prProb > 0).
        matrix: Name of a scoring matrix in ``data/`` or available on the NCBI
            BLAST FTP server (e.g. ``"PAM250"``, ``"BLOSUM62"``).
        matrix_file: Path to a custom matrix file; overrides *matrix*.

    Returns:
        ``(out_op, out_all)`` paths.

    Raises:
        mutadock.mutation.exceptions.PDBFileError: If the structure cannot be read.
        CSVGenerationError: If the structure contains no residues.
        MutationError: If a CIF input cannot be converted, or the matrix cannot
            be loaded or downloaded.
    """
    # The parser below is PDB-only, so convert first. This mirrors what the
    # md_csv_generator CLI already does, and must happen before the default
    # output names are derived: removesuffix('.pdb') leaves '.cif' in place,
    # which would yield '4QJR.cif_mutations_all.csv'.
    if pdb_file.endswith(".cif"):
        pdb_file = convert_cif_pdb(pdb_file)
        logger.info("Converted CIF input to PDB: %s", pdb_file)

    if not out_all:
        out_all = f"{pdb_file.removesuffix('.pdb')}_mutations_all.csv"
    if not out_op:
        out_op = f"{pdb_file.removesuffix('.pdb')}_mutations.csv"

    if out_all == out_op:
        out_all = out_all.removesuffix(".csv") + "_all.csv"
    residues = get_residues(pdb_file)
    if not residues:
        raise CSVGenerationError(f"No residues found in PDB file '{pdb_file}'")

    backup(out_op)
    backup(out_all)
    f = open(out_op, "w")
    f_all = open(out_all, "w")

    writer_all = csv.writer(f_all)
    writer_op = csv.writer(f)
    header = [
        "sr",
        "pdb",
        "chain",
        "position",
        "wtAA",
        "prAA",
        "wtProb",
        "prProb",
    ]
    writer_all.writerow(header)
    writer_op.writerow(header)
    count1 = 1
    count2 = 1
    aa_dict = get_dict()
    score_dict = resolve_matrix(matrix, matrix_file)
    for key in residues:
        residue = residues[key]
        if residue[2] not in aa_dict or residue[2] not in score_dict:
            logger.warning(
                "Skipping non-standard residue '%s' (chain %s, position %s) "
                "not found in the substitution matrix.",
                residue[2],
                residue[0],
                residue[1],
            )
            continue
        for aa in aa_dict:
            if aa == residue[2]:
                continue
            if aa not in score_dict[residue[2]]:
                continue
            prProb = float(score_dict[residue[2]][aa] / 100)
            row = [
                count1,
                pdb_file.removesuffix(".pdb"),
                residue[0],
                residue[1],
                (residue[2]),
                (aa),
                float(score_dict[residue[2]][residue[2]] / 100),
                prProb,
            ]
            writer_all.writerow(row)
            if prProb > 0.0:
                row[0] = count2
                writer_op.writerow(row)
                count2 += 1
            count1 += 1
    f.close()
    f_all.close()
    return out_op, out_all


def get_residues(file: str) -> dict[int, tuple[str, int, str]]:
    """Parse residue information from a PDB file.

    Args:
        file: Path to the PDB file.

    Returns:
        Mapping of sequential index to ``(chain_id, position, residue_name)``.

    Raises:
        mutadock.mutation.exceptions.PDBFileError: If the file is not found.
    """
    residues: dict[int, tuple[str, int, str]] = {}
    count = 1
    parser = PDBParser(PERMISSIVE=1)
    try:
        structure = parser.get_structure(file, file)
    except FileNotFoundError as e:
        raise PDBFileError(f"PDB file not found: '{file}'") from e
    for model in structure:
        for chain in model:
            for residue in chain:
                full_id = residue.get_full_id()
                chain_id = full_id[2]
                position = full_id[3][1]
                name = residue.get_resname()
                residues[count] = (chain_id, position, name)
                count += 1
    return residues


def build_parser() -> argparse.ArgumentParser:
    """Build the ``md_csv_generator`` argument parser (also used by ``md_gui``)."""
    parser = argparse.ArgumentParser(
        description="Generate all possible single-residue mutations for a PDB file, scored by a substitution matrix.",
        epilog="Written by Naisarg Patel (https://github.com/naisarg14)",
    )
    parser.add_argument(
        "-i",
        "--input",
        help="PDB File for predicting mutations",
        metavar="PDB",
        required=True,
    )
    parser.add_argument(
        "-o", "--positive", help="Output CSV for only non-zero values", metavar="FILE"
    )
    parser.add_argument(
        "-O", "--all", help="Output CSV for all posible mutations", metavar="FILE"
    )
    parser.add_argument(
        "--matrix",
        default="PAM250",
        help=(
            "Scoring matrix name (default: PAM250). Must be present in data/ or available "
            "at https://ftp.ncbi.nih.gov/blast/matrices/ — it will be downloaded automatically "
            "if not found locally. Examples: BLOSUM62, PAM30, PAM70."
        ),
        metavar="NAME",
    )
    parser.add_argument(
        "--matrix-file",
        default=None,
        help="Path to a custom substitution matrix file (overrides --matrix).",
        metavar="FILE",
    )
    return parser


def get_inputs() -> tuple[str, Optional[str], Optional[str], str, Optional[str]]:
    parser = build_parser()

    args = parser.parse_args()

    pdb_file = args.input

    pdb_path = Path(pdb_file)
    if not pdb_path.is_absolute():
        logger.info("Assuming current directory as root since path not specified.")
        full_pdb_path = Path.cwd() / pdb_file
    else:
        full_pdb_path = pdb_path

    if full_pdb_path.suffix == ".cif":
        try:
            full_pdb_path = Path(convert_cif_pdb(str(full_pdb_path)))
        except MutationError as e:
            logger.error("Error converting CIF to PDB: %s", e)
            sys.exit(2)

    if not full_pdb_path.is_file():
        sys.exit(
            "No such file found in current directory, enter full path for other directories."
        )

    if full_pdb_path.suffix != ".pdb":
        sys.exit("Given file is not a PDB file, input should be a PDB file.")

    return str(full_pdb_path), args.positive, args.all, args.matrix, args.matrix_file


if __name__ == "__main__":
    main()
