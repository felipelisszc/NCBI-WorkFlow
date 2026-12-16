#!/usr/bin/env python3
"""Filter a FASTA file to retain the highest-scoring sequence per species.

Reads large FASTA files in a streaming manner, parses taxonomic metadata from
sequence headers, scores sequences based on unambiguous base count and length,
and outputs a filtered FASTA file alongside a semicolon-delimited taxonomy CSV.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Iterator

CANONICAL_BASES = frozenset("ACGTUacgtu")
FASTA_LINE_WIDTH = 60

ORDER_PATTERN = re.compile(r"(?:^|[,;\s])o:([^,;\s]+)")
FAMILY_PATTERN = re.compile(r"(?:^|[,;\s])f:([^,;\s]+)")
GENUS_PATTERN = re.compile(r"(?:^|[,;\s])g:([^,;\s]+)")
SPECIES_PATTERN = re.compile(r"(?:^|[,;\s])s:([^,;\s]+)")
TOKEN_SPLIT_PATTERN = re.compile(r"[\s;]")
NON_WORD_PATTERN = re.compile(r"[^\w-]")


def parse_fasta(file_path: Path) -> Iterator[tuple[str, str]]:
    """Yield `(header, sequence)` tuples from a FASTA file without loading all into RAM.

    Args:
        file_path: Path to the input FASTA file.

    Yields:
        Tuples containing the raw header (without leading `>`) and the concatenated
        sequence string.
    """
    header: str | None = None
    seq_parts: list[str] = []

    with file_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)

        if header is not None:
            yield header, "".join(seq_parts)


def _extract_tag(pattern: re.Pattern[str], header: str) -> str | None:
    """Extract and normalize a taxonomy tag value from a FASTA header."""
    match = pattern.search(header)
    if not match:
        return None
    value = match.group(1).strip().replace(" ", "_")
    return value or None


def extract_taxonomy_info(header: str) -> tuple[str, str, str, str, str]:
    """Extract order, family, genus, species, and accession from a FASTA header.

    Supports key-value tags (`o:`, `f:`, `g:`, `s:`) as well as fallback parsing
    for NCBI-style headers (`>ACCESSION Genus species ...`).

    Args:
        header: FASTA header line without the leading `>`.

    Returns:
        A tuple of `(order, family, genus, species, accession)`.
    """
    clean_header = header.strip()
    accession = TOKEN_SPLIT_PATTERN.split(clean_header)[0] or "Unknown_Accession"

    order = _extract_tag(ORDER_PATTERN, clean_header) or "Unknown_Order"
    family = _extract_tag(FAMILY_PATTERN, clean_header) or "Unknown_Family"
    genus = _extract_tag(GENUS_PATTERN, clean_header)
    species = _extract_tag(SPECIES_PATTERN, clean_header)

    if not species:
        tokens = clean_header.split()
        if len(tokens) >= 3:
            genus_token = NON_WORD_PATTERN.sub("", tokens[1])
            epithet_token = NON_WORD_PATTERN.sub("", tokens[2])
            species = f"{genus_token}_{epithet_token}".strip("_") or "Unknown_Species"
            if not genus and genus_token:
                genus = genus_token
        elif len(tokens) == 2:
            species = NON_WORD_PATTERN.sub("_", tokens[1]).strip("_") or "Unknown_Species"
        else:
            species = "Unknown_Species"

    if not genus or genus.lower() == "none":
        if "_" in species:
            genus = species.split("_", maxsplit=1)[0] or "Unknown_Genus"
        else:
            genus = "Unknown_Genus"

    return order, family, genus, species, accession


def count_ambiguous_bases(sequence: str) -> int:
    """Count bases outside canonical nucleotide characters (`A`, `C`, `G`, `T`, `U`)."""
    return sum(1 for base in sequence if base not in CANONICAL_BASES)


def score_sequence(sequence: str) -> tuple[int, int, int]:
    """Compute a ranking tuple favoring longer, less ambiguous sequences.

    Ranking order:
        1. Highest number of unambiguous (canonical) bases.
        2. Lowest number of ambiguous bases.
        3. Longest total sequence length.
    """
    total_len = len(sequence)
    ambiguous_cnt = count_ambiguous_bases(sequence)
    clean_len = total_len - ambiguous_cnt
    return (clean_len, -ambiguous_cnt, total_len)


def process_fasta(
    input_path: Path,
    output_fasta_path: Path,
    output_csv_path: Path,
) -> None:
    """Filter FASTA sequences to keep the highest-scoring entry per species.

    Args:
        input_path: Path to the source FASTA file.
        output_fasta_path: Destination path for the filtered FASTA output.
        output_csv_path: Destination path for the taxonomy summary CSV.

    Raises:
        FileNotFoundError: If `input_path` does not exist.
    """
    if not input_path.is_file():
        raise FileNotFoundError(f"Input FASTA file not found: {input_path}")

    # Maps species -> (score, order, family, genus, accession, sequence)
    best_by_species: dict[str, tuple[tuple[int, int, int], str, str, str, str, str]] = {}
    total_sequences = 0

    print(f"Reading and processing FASTA file: {input_path}")
    for raw_header, sequence in parse_fasta(input_path):
        total_sequences += 1
        order, family, genus, species, accession = extract_taxonomy_info(raw_header)
        current_score = score_sequence(sequence)

        existing = best_by_species.get(species)
        if existing is None or current_score > existing[0]:
            best_by_species[species] = (
                current_score,
                order,
                family,
                genus,
                accession,
                sequence,
            )

    output_fasta_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing filtered FASTA to: {output_fasta_path}")
    with output_fasta_path.open("w", encoding="utf-8") as fasta_out:
        for species, (_, order, family, genus, accession, sequence) in best_by_species.items():
            formatted_header = f">{order}_{family}_{species} {accession}"
            fasta_out.write(f"{formatted_header}\n")
            for start in range(0, len(sequence), FASTA_LINE_WIDTH):
                fasta_out.write(f"{sequence[start:start + FASTA_LINE_WIDTH]}\n")

    output_csv_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Writing taxonomy table to: {output_csv_path}")
    with output_csv_path.open("w", encoding="utf-8-sig", newline="") as csv_out:
        writer = csv.writer(csv_out, delimiter=";")
        writer.writerow(["Order", "Family", "Genus", "Species", "Accession"])
        for species, (_, order, family, genus, accession, _) in best_by_species.items():
            writer.writerow([order, family, genus, species, accession])

    print("Processing complete.")
    print(f"  Total sequences read: {total_sequences}")
    print(f"  Species retained:     {len(best_by_species)}")
    print(f"  Outputs generated:    '{output_fasta_path}' and '{output_csv_path}'")


def build_arg_parser() -> argparse.ArgumentParser:
    """Create the command-line argument parser."""
    parser = argparse.ArgumentParser(
        description="Select the highest-quality sequence per species from a FASTA file."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path("seqs_ITS.fasta"),
        help="Input FASTA file path (default: seqs_ITS.fasta).",
    )
    parser.add_argument(
        "-o",
        "--output-fasta",
        type=Path,
        default=Path("filtered_sequences.fasta"),
        help="Output filtered FASTA file path (default: filtered_sequences.fasta).",
    )
    parser.add_argument(
        "-c",
        "--output-csv",
        type=Path,
        default=Path("taxonomy_summary.csv"),
        help="Output taxonomy CSV file path (default: taxonomy_summary.csv).",
    )
    return parser


def main() -> None:
    """Entry point for CLI execution."""
    args = build_arg_parser().parse_args()
    process_fasta(
        input_path=args.input,
        output_fasta_path=args.output_fasta,
        output_csv_path=args.output_csv,
    )


if __name__ == "__main__":
    main()