#!/usr/bin/env python3
"""Concatenation of aligned FASTA files for matK and rbcL markers.

Reads two pre-aligned FASTA files, resolves duplicate taxa by retaining the
sequence with the highest number of valid bases (A, C, G, T), fills missing
markers with gaps ('-'), and outputs the concatenated matrix, a partition file
(RAxML/IQ-TREE format), and an execution log.
"""

from __future__ import annotations

import argparse
import logging
import re
from dataclasses import dataclass
from pathlib import Path

# Matches standard accessions (1-3 letters + digits), WGS (4 letters + digits),
# versions (.1 / _1), and typical voucher/sample codes (e.g., ARAUCA776, voucher123).
ACCESSION_PATTERN = re.compile(
    r"^(?P<taxon>.+?)_(?P<accession>(?:[A-Z]{1,4}\d{5,12}(?:[._]\d+)?|[A-Z]{2,12}\d{1,8}))$",
    re.IGNORECASE,
)

VALID_BASES = frozenset({"A", "C", "G", "T"})


@dataclass(frozen=True)
class SequenceRecord:
    """Represents an aligned sequence and its corresponding accession code."""

    accession: str
    sequence: str

    @property
    def valid_bases(self) -> int:
        """Returns the number of A, C, G, or T bases in the sequence."""
        return sum(1 for base in self.sequence if base in VALID_BASES)


def setup_logger(log_file: Path) -> logging.Logger:
    """Configures logging to display messages in the console and save warnings to a file."""
    logger = logging.getLogger("concatenate_markers")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    formatter = logging.Formatter("%(levelname)s: %(message)s")

    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.WARNING)
    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    return logger


def extract_taxon_and_accession(header: str) -> tuple[str, str]:
    """Splits a FASTA header into (taxon, accession) when an accession/voucher suffix is present."""
    tokens = header.strip().split()
    first_token = tokens[0] if tokens else ""
    clean_header = re.sub(r"_+", "_", first_token).strip("_")

    if not clean_header:
        raise ValueError(f"Empty or invalid FASTA header: '{header}'")

    match = ACCESSION_PATTERN.match(clean_header)
    if match:
        taxon = match.group("taxon")
        accession = re.sub(r"_(\d+)$", r".\1", match.group("accession"))
        return taxon, accession

    return clean_header, ""


def read_fasta(
    fasta_path: str | Path,
    logger: logging.Logger | None = None,
) -> dict[str, SequenceRecord]:
    """Reads an aligned FASTA file and returns a dictionary of {taxon: SequenceRecord}.

    For duplicate taxa, retains the sequence with the highest number of valid bases (A, C, G, T).
    """
    path = Path(fasta_path)
    if not path.is_file():
        raise FileNotFoundError(f"File not found: {path}")

    sequences: dict[str, SequenceRecord] = {}
    current_header: str | None = None
    seq_lines: list[str] = []

    def _register(header: str, lines: list[str]) -> None:
        taxon, accession = extract_taxon_and_accession(header)
        seq = "".join(lines).replace(" ", "").upper()
        new_record = SequenceRecord(accession=accession, sequence=seq)
        new_label = accession or "(no_accession)"

        if taxon in sequences:
            current = sequences[taxon]
            current_label = current.accession or "(no_accession)"

            if new_record.valid_bases > current.valid_bases:
                sequences[taxon] = new_record
                msg = (
                    f"Duplicate taxon '{taxon}' in '{path.name}': "
                    f"replacing '{current_label}' ({current.valid_bases} valid bp) "
                    f"with '{new_label}' ({new_record.valid_bases} valid bp)."
                )
            else:
                msg = (
                    f"Duplicate taxon '{taxon}' in '{path.name}': "
                    f"keeping '{current_label}' ({current.valid_bases} valid bp) "
                    f"and ignoring '{new_label}' ({new_record.valid_bases} valid bp)."
                )

            if logger:
                logger.warning(msg)
            return

        sequences[taxon] = new_record

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header is not None:
                    _register(current_header, seq_lines)
                current_header = line[1:]
                seq_lines = []
            else:
                seq_lines.append(line)

        if current_header is not None:
            _register(current_header, seq_lines)

    if not sequences:
        raise ValueError(f"File '{path.name}' contains no valid sequences.")

    lengths = {len(rec.sequence) for rec in sequences.values()}
    if len(lengths) > 1:
        raise ValueError(
            f"Sequences have unequal lengths in '{path.name}': "
            f"{sorted(lengths)}. Ensure the input file is aligned."
        )

    return sequences


def concatenate_markers(
    matk_file: str | Path,
    rbcl_file: str | Path,
    output_fasta: str | Path,
    output_partition: str | Path,
    log_file: str | Path = "concatenation_log.txt",
) -> None:
    """Concatenates matK and rbcL alignments and writes the partition file."""
    log_path = Path(log_file)
    logger = setup_logger(log_path)

    matk_dict = read_fasta(matk_file, logger=logger)
    rbcl_dict = read_fasta(rbcl_file, logger=logger)

    len_matk = len(next(iter(matk_dict.values())).sequence)
    len_rbcl = len(next(iter(rbcl_dict.values())).sequence)

    all_taxa = sorted(set(matk_dict) | set(rbcl_dict))
    matk_only = sum(1 for t in all_taxa if t in matk_dict and t not in rbcl_dict)
    rbcl_only = sum(1 for t in all_taxa if t in rbcl_dict and t not in matk_dict)

    output_path = Path(output_fasta)
    with output_path.open("w", encoding="utf-8") as handle:
        for taxon in all_taxa:
            matk_rec = matk_dict.get(taxon)
            rbcl_rec = rbcl_dict.get(taxon)

            seq_matk = matk_rec.sequence if matk_rec else "-" * len_matk
            seq_rbcl = rbcl_rec.sequence if rbcl_rec else "-" * len_rbcl

            accessions = [
                rec.accession
                for rec in (matk_rec, rbcl_rec)
                if rec is not None and rec.accession
            ]
            header = f"{taxon}_{'_'.join(accessions)}" if accessions else taxon
            handle.write(f">{header}\n{seq_matk}{seq_rbcl}\n")

    partition_path = Path(output_partition)
    partition_path.write_text(
        f"DNA, matK = 1-{len_matk}\n"
        f"DNA, rbcL = {len_matk + 1}-{len_matk + len_rbcl}\n",
        encoding="utf-8",
    )

    logger.info("Concatenation completed successfully.")
    logger.info("Total unique taxa: %d", len(all_taxa))
    logger.info("matK only (rbcL missing): %d", matk_only)
    logger.info("rbcL only (matK missing): %d", rbcl_only)
    logger.info("Length — matK: %d bp | rbcL: %d bp | Total: %d bp", len_matk, len_rbcl, len_matk + len_rbcl)
    logger.info("Generated files: %s | %s | %s", output_path, partition_path, log_path)


def parse_args() -> argparse.Namespace:
    """Parses command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Concatenate aligned matK and rbcL FASTA files and generate a partition file."
    )
    parser.add_argument(
        "--matk",
        default="matK_trimmed.fasta",
        help="Aligned matK FASTA file (default: matK_trimmed.fasta).",
    )
    parser.add_argument(
        "--rbcl",
        default="rbcL_trimmed.fasta",
        help="Aligned rbcL FASTA file (default: rbcL_trimmed.fasta).",
    )
    parser.add_argument(
        "-o",
        "--output-fasta",
        default="concatenated_matK_rbcL.fasta",
        help="Output concatenated FASTA file (default: concatenated_matK_rbcL.fasta).",
    )
    parser.add_argument(
        "-p",
        "--output-partition",
        default="partitions.txt",
        help="Output partition file (default: partitions.txt).",
    )
    parser.add_argument(
        "-l",
        "--log",
        default="concatenation_log.txt",
        help="Log file for duplicate taxon warnings (default: concatenation_log.txt).",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    concatenate_markers(
        matk_file=args.matk,
        rbcl_file=args.rbcl,
        output_fasta=args.output_fasta,
        output_partition=args.output_partition,
        log_file=args.log,
    )