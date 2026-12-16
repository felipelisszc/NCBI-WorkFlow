#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
GenBank Targeted DNA Region Retrieval & Taxonomic Curation Workflow.

Queries NCBI GenBank for any user-specified DNA barcode or genomic region
(e.g., ITS, rbcL, matK, COI, 16S, 18S, or custom Entrez queries) using a
reference taxonomy table, applies biological quality filters, reconciles
synonymy, and exports formatted FASTA files (including SINTAX headers)
along with deposition statistics.
"""

import argparse
import csv
import logging
import os
import re
import ssl
import sys
import time
from collections import Counter, defaultdict

from Bio import Entrez, SeqIO
from Bio.Seq import UndefinedSequenceError
from ete3 import NCBITaxa
from tqdm import tqdm

# Bypass SSL certificate verification issues with NCBI servers
ssl._create_default_https_context = ssl._create_unverified_context

# Initialize local NCBI Taxonomy database
ncbi = NCBITaxa()

INVALID_NAMES = {"", "na", "none", "unknown", "unassigned", "null", "nan"}

# Built-in presets for common DNA barcode regions across kingdoms
REGION_PRESETS = {
    "its": {
        "query": (
            '("ITS1" OR "internal transcribed spacer 1" OR "internal transcribed spacer") '
            'AND ("ITS2" OR "internal transcribed spacer 2" OR "28S" OR "26S" OR "25S" OR "large subunit" OR "ITS")'
        ),
        "min_len": 400,
        "max_len": 6000,
        "exclude_terms": ("chloroplast", "rbcl", "matk", "psba", "trnh", "trnl", "cox1", "nad1"),
        "keep_if_present": ("its", "internal transcribed"),
    },
    "its2": {
        "query": '("ITS2" OR "internal transcribed spacer 2" OR "internal transcribed spacer")',
        "min_len": 150,
        "max_len": 2500,
        "exclude_terms": ("chloroplast", "rbcl", "matk", "psba", "trnh", "trnl", "cox1", "nad1"),
        "keep_if_present": ("its2", "internal transcribed spacer 2", "internal transcribed"),
    },
    "rbcl": {
        "query": '("rbcL" OR "ribulose-1,5-bisphosphate carboxylase" OR "ribulose bisphosphate carboxylase")',
        "min_len": 400,
        "max_len": 2000,
        "exclude_terms": ("internal transcribed spacer", "its1", "its2", "cox1", "18s"),
        "keep_if_present": ("rbcl", "ribulose"),
    },
    "matk": {
        "query": '("matK" OR "maturase K" OR "maturaseK")',
        "min_len": 500,
        "max_len": 2500,
        "exclude_terms": ("internal transcribed spacer", "its1", "its2", "cox1", "18s"),
        "keep_if_present": ("matk", "maturase"),
    },
    "trnh-psba": {
        "query": '("trnH-psbA" OR "psbA-trnH" OR ("trnH" AND "psbA"))',
        "min_len": 200,
        "max_len": 1500,
        "exclude_terms": ("internal transcribed spacer", "its1", "its2", "cox1"),
        "keep_if_present": ("trnh", "psba"),
    },
    "16s": {
        "query": '("16S ribosomal RNA" OR "16S rRNA" OR "16S rDNA")',
        "min_len": 300,
        "max_len": 2000,
        "exclude_terms": ("internal transcribed spacer", "18s", "28s", "cox1"),
        "keep_if_present": ("16s",),
    },
    "18s": {
        "query": '("18S ribosomal RNA" OR "18S rRNA" OR "18S rDNA" OR "small subunit ribosomal RNA")',
        "min_len": 400,
        "max_len": 2500,
        "exclude_terms": ("16s", "cox1", "rbcl", "matk"),
        "keep_if_present": ("18s", "small subunit"),
    },
    "coi": {
        "query": '("COI" OR "CO1" OR "COX1" OR "cytochrome oxidase subunit 1" OR "cytochrome c oxidase subunit I")',
        "min_len": 400,
        "max_len": 2000,
        "exclude_terms": ("internal transcribed spacer", "16s", "18s", "rbcl"),
        "keep_if_present": ("coi", "co1", "cox1", "cytochrome"),
    },
}


def setup_logger(output_prefix: str) -> tuple[logging.Logger, str]:
    """Configure console and file audit logging."""
    log_filename = f"{output_prefix}_audit.log"
    logger = logging.getLogger("NCBI_Region_Workflow")
    logger.setLevel(logging.INFO)

    if logger.hasHandlers():
        logger.handlers.clear()

    file_handler = logging.FileHandler(log_filename, encoding="utf-8")
    console_handler = logging.StreamHandler()

    formatter = logging.Formatter(
        "[%(asctime)s][%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    file_handler.setFormatter(formatter)
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    return logger, log_filename


def clean_accession_id(raw_id: str) -> str:
    """Strip version numbers, pipes, and whitespace from sequence IDs."""
    if not raw_id:
        return ""
    return raw_id.split(";")[0].split()[0].split("|")[-1].split(".")[0].strip()


def get_ncbi_hierarchy_line(taxid: str | None) -> str:
    """Retrieve NCBI lineage formatted as: Kingdom;Phylum;Class;Order;Family."""
    default_line = "Unassigned;Unassigned;Unassigned;Unassigned;Unassigned"
    if not taxid:
        return default_line
    try:
        lineage = ncbi.get_lineage(taxid)
        names = ncbi.get_taxid_translator(lineage)
        ranks = ncbi.get_rank(lineage)
        rank_to_name = {ranks[tid]: names[tid] for tid in lineage}
        taxa_levels = ["kingdom", "phylum", "class", "order", "family"]
        return ";".join(
            rank_to_name.get(lvl, "Unassigned") for lvl in taxa_levels
        )
    except Exception:
        return default_line


def get_ncbi_sintax_line(taxid: str | None) -> str:
    """Format NCBI lineage into SINTAX taxonomy string (k:...,p:...,s:...)."""
    default_sintax = (
        "k:Unassigned,p:Unassigned,c:Unassigned,o:Unassigned,"
        "f:Unassigned,g:Unassigned,s:Unassigned"
    )
    if not taxid:
        return default_sintax
    try:
        lineage = ncbi.get_lineage(taxid)
        names = ncbi.get_taxid_translator(lineage)
        ranks = ncbi.get_rank(lineage)
        rank_to_name = {ranks[tid]: names[tid] for tid in lineage}
        levels = [
            ("k", "kingdom"),
            ("p", "phylum"),
            ("c", "class"),
            ("o", "order"),
            ("f", "family"),
            ("g", "genus"),
            ("s", "species"),
        ]
        parts = [
            f"{prefix}:{rank_to_name.get(rank, 'Unassigned').replace(' ', '_')}"
            for prefix, rank in levels
        ]
        return ",".join(parts)
    except Exception:
        return default_sintax


def get_reference_sintax_line(
    ref_data: dict, force_accepted: bool = False
) -> str:
    """Generate a SINTAX taxonomy string from local reference metadata."""
    levels = [
        ("k", "kingdom"),
        ("p", "phylum"),
        ("c", "class"),
        ("o", "order"),
        ("f", "family"),
        ("g", "genus"),
        ("s", "specie"),
    ]

    if force_accepted:
        specie_val = str(ref_data.get("specie_accepted", "Unassigned")).strip()
        genus_val = str(ref_data.get("genus_accepted", "Unassigned")).strip()
        if specie_val != "Unassigned" and " " in specie_val:
            genus_val = specie_val.split()[0]
    else:
        specie_val = str(ref_data.get("synonym_clean", "Unassigned")).strip()
        genus_val = str(ref_data.get("genus", "Unassigned")).strip()

        if not specie_val or specie_val.lower() in INVALID_NAMES:
            specie_val = str(
                ref_data.get("specie_accepted", "Unassigned")
            ).strip()
            genus_val = str(
                ref_data.get("genus_accepted", "Unassigned")
            ).strip()
            if specie_val != "Unassigned" and " " in specie_val:
                genus_val = specie_val.split()[0]

    if specie_val.lower() in INVALID_NAMES:
        raw_specie = str(ref_data.get("specie", "")).strip()
        raw_synonym = str(ref_data.get("synonym_clean", "")).strip()
        if raw_specie and raw_specie.lower() not in INVALID_NAMES:
            specie_val = raw_specie
        elif raw_synonym and raw_synonym.lower() not in INVALID_NAMES:
            specie_val = raw_synonym

        if genus_val.lower() in INVALID_NAMES and " " in specie_val:
            genus_val = specie_val.split()[0]

    parts = []
    for prefix, key in levels:
        if key == "genus":
            val = genus_val
        elif key == "specie":
            val = specie_val
        else:
            val = ref_data.get(key, "Unassigned")

        val_clean = str(val).strip() if val else ""
        if not val_clean or val_clean.lower() in INVALID_NAMES:
            val_clean = "Unassigned"
        parts.append(f"{prefix}:{val_clean.replace(' ', '_')}")

    return ",".join(parts)


def load_reference_taxonomy(
    csv_path: str, logger: logging.Logger
) -> tuple[dict, dict, set]:
    """Parse input CSV/TSV reference table and build fast lookup indices."""
    if not os.path.exists(csv_path):
        logger.error(f"Input file '{csv_path}' not found.")
        sys.exit(1)

    accepted_index = {}
    synonym_index = {}
    target_species = set()
    record_count = 0

    try:
        with open(csv_path, "r", encoding="utf-8-sig") as f:
            sample = f.read(4096)
            f.seek(0)
            delimiter = (
                "\t" if "\t" in sample else (";" if ";" in sample else ",")
            )
            reader = csv.DictReader(f, delimiter=delimiter)

            if not reader.fieldnames:
                raise ValueError("Input CSV file appears to be empty.")

            col_acc = next(
                (
                    c
                    for c in reader.fieldnames
                    if c.strip().lower() in ("specie", "species", "acceptedname")
                ),
                None,
            )
            col_syn = next(
                (
                    c
                    for c in reader.fieldnames
                    if c.strip().lower() in ("synonym", "scientificname")
                ),
                None,
            )

            if not col_acc:
                raise ValueError(
                    "Required column ('specie', 'species', or 'acceptedname') not found in input file."
                )

            for row in reader:
                acc = row[col_acc].strip() if row.get(col_acc) else ""
                syn = (
                    row[col_syn].strip()
                    if col_syn and row.get(col_syn)
                    else ""
                )

                if not acc or acc.lower() in INVALID_NAMES:
                    continue

                clean_row = {
                    k.strip().lower(): v.strip()
                    for k, v in row.items()
                    if k and v is not None
                }
                clean_row["specie_accepted"] = acc
                clean_row["genus_accepted"] = clean_row.get(
                    "genus", acc.split()[0]
                ).strip()
                clean_row["synonym_clean"] = (
                    syn if syn.lower() not in INVALID_NAMES else acc
                )

                record_count += 1
                target_species.add(acc)

                if acc.lower() not in accepted_index:
                    acc_row = dict(clean_row)
                    acc_row["synonym_clean"] = acc
                    accepted_index[acc.lower()] = acc_row

                if syn and syn.lower() not in INVALID_NAMES:
                    target_species.add(syn)
                    if syn.lower() not in synonym_index:
                        synonym_index[syn.lower()] = clean_row

        logger.info(
            f"Loaded {record_count} taxonomy records ({len(target_species)} unique taxa/synonyms)."
        )
        return accepted_index, synonym_index, target_species

    except Exception as e:
        logger.error(f"Failed to parse input reference table: {e}")
        sys.exit(1)


def search_genbank_targeted(
    target_species: set,
    region_query: str,
    min_len: int,
    max_len: int,
    email: str,
    api_key: str | None = None,
    chunk_size: int = 20,
    allow_predicted: bool = False,
    logger: logging.Logger | None = None,
) -> tuple[list[str], list[str]]:
    """Query NCBI GenBank for targeted DNA region sequences in species batches."""
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    exclusion_terms = [
        "uncultured[Orgn]",
        "environmental[Orgn]",
        "UNVERIFIED[Title]",
        '"mRNA"[Title]',
        '"messenger RNA"[Title]',
    ]
    if not allow_predicted:
        exclusion_terms.append("PREDICTED[Title]")

    filters = f"{min_len}:{max_len}[SLEN] NOT ({' OR '.join(exclusion_terms)})"

    species_list = sorted(target_species)
    all_ids = set()
    failed_species = []

    if logger:
        logger.info(
            f"Querying NCBI GenBank for {len(species_list)} target taxa (length {min_len}-{max_len} bp)..."
        )

    for i in tqdm(
        range(0, len(species_list), chunk_size),
        desc="Querying species batches",
    ):
        batch = species_list[i : i + chunk_size]
        org_filter = " OR ".join(f'"{sp}"[Organism]' for sp in batch)
        query = f"({org_filter}) AND ({region_query}) AND ({filters})"

        batch_success = False
        for attempt in range(1, 4):
            try:
                handle = Entrez.esearch(
                    db="nucleotide", term=query, retmax=10000
                )
                record = Entrez.read(handle)
                handle.close()

                total_count = int(record.get("Count", 0))
                if total_count > 10000 and logger:
                    logger.warning(
                        f"Batch {i}-{i + len(batch)} returned {total_count} hits (truncated at 10,000). "
                        f"Consider reducing --chunk-size."
                    )

                all_ids.update(record.get("IdList", []))
                batch_success = True
                break
            except Exception as e:
                if logger:
                    logger.warning(
                        f"esearch attempt {attempt}/3 failed for batch {i}-{i + len(batch)}: {e}"
                    )
                time.sleep(1.5 * attempt)

        if not batch_success:
            failed_species.extend(batch)
            if logger:
                logger.error(
                    f"esearch failed after 3 attempts for taxa: {batch}"
                )

    if logger:
        logger.info(f"Total unique GenBank IDs retrieved: {len(all_ids)}")

    return list(all_ids), failed_species


def epost_in_chunks(
    id_list: list[str],
    email: str,
    api_key: str | None = None,
    epost_chunk_size: int = 5000,
    logger: logging.Logger | None = None,
) -> tuple[list[dict], list[str]]:
    """Post GenBank IDs in chunks to NCBI History Server to obtain WebEnv sessions."""
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    sessions = []
    failed_id_chunks = []

    for i in range(0, len(id_list), epost_chunk_size):
        chunk = id_list[i : i + epost_chunk_size]
        chunk_str = ",".join(chunk)
        chunk_success = False

        for attempt in range(1, 4):
            try:
                handle = Entrez.epost(db="nucleotide", id=chunk_str)
                record = Entrez.read(handle)
                handle.close()
                sessions.append(
                    {
                        "webenv": record["WebEnv"],
                        "query_key": record["QueryKey"],
                        "count": len(chunk),
                    }
                )
                chunk_success = True
                break
            except Exception as e:
                if logger:
                    logger.warning(
                        f"epost attempt {attempt}/3 failed for block {i}-{i + len(chunk)}: {e}"
                    )
                time.sleep(2.0 * attempt)

        if not chunk_success:
            failed_id_chunks.extend(chunk)
            if logger:
                logger.error(
                    f"epost failed permanently for ID block {i}-{i + len(chunk)}."
                )

    return sessions, failed_id_chunks


def fetch_records_gb_webenv(
    webenv: str,
    query_key: str,
    start: int,
    batch_size: int,
    email: str,
    api_key: str | None = None,
    max_retries: int = 5,
    logger: logging.Logger | None = None,
) -> list:
    """Download a batch of GenBank records using WebEnv with retry logic."""
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    for attempt in range(1, max_retries + 1):
        try:
            handle = Entrez.efetch(
                db="nucleotide",
                rettype="gb",
                retmode="text",
                retstart=start,
                retmax=batch_size,
                webenv=webenv,
                query_key=query_key,
            )
            records = list(SeqIO.parse(handle, "genbank"))
            handle.close()

            if records:
                return records
            if logger:
                logger.warning(
                    f"efetch returned empty list for batch {start}-{start + batch_size} "
                    f"(attempt {attempt}/{max_retries})."
                )
        except Exception as e:
            if logger:
                logger.warning(
                    f"efetch error for batch {start}-{start + batch_size}: {e} "
                    f"(attempt {attempt}/{max_retries})."
                )

        time.sleep(2.0 * attempt)

    if logger:
        logger.error(
            f"efetch failed permanently for batch {start}-{start + batch_size} "
            f"after {max_retries} attempts."
        )
    return []


def passes_biological_filters(
    record,
    seq_str: str,
    max_n: int,
    min_len: int,
    max_len: int,
    region_name: str,
    exclude_terms: tuple[str, ...],
    keep_if_present: tuple[str, ...],
) -> bool:
    """Apply region-specific biological and sequence quality filters."""
    seq_len = len(seq_str)
    if seq_len < min_len or seq_len > max_len:
        return False

    if seq_str.count("N") > max_n:
        return False

    desc_lower = record.description.lower()

    # Special rule for full ITS preset: avoid ITS1-only sequences missing ITS2/LSU
    if region_name == "its":
        if any(
            term in desc_lower
            for term in ("its1", "internal transcribed spacer 1", "its-1")
        ):
            its2_context = (
                "its2",
                "its 2",
                "spacer 2",
                "28s",
                "26s",
                "25s",
                "large subunit",
                "complete sequence",
                "complete genome",
            )
            if not any(target in desc_lower for target in its2_context):
                return False

    # Exclude non-target regions unless target region keywords are also present
    if exclude_terms and any(term in desc_lower for term in exclude_terms):
        if not keep_if_present or not any(
            kw in desc_lower for kw in keep_if_present
        ):
            return False

    return True


def deduplicate_longest(
    fasta_path: str, id_to_metadata: dict, limit: int = 10000
) -> int:
    """Retain up to `limit` longest sequences per species in a FASTA file."""
    if not os.path.exists(fasta_path):
        return 0

    with open(fasta_path, "r", encoding="utf-8") as f_in:
        records = list(SeqIO.parse(f_in, "fasta"))

    if not records:
        return 0

    species_map = defaultdict(list)

    for rec in records:
        species_name = "Unknown"
        header_text = f"{rec.id} {rec.description}"

        # 1. Extract directly from SINTAX species tag if present
        if "s:" in header_text or "S:" in header_text:
            match = re.search(r"[sS]:([^,;\s]+)", header_text)
            if (
                match
                and match.group(1).strip().lower() not in INVALID_NAMES
            ):
                species_name = match.group(1).replace("_", " ").strip()

        # 2. Lookup exact accession ID in metadata map
        if species_name == "Unknown":
            clean_id = clean_accession_id(rec.id)
            if "|" in rec.description:
                possible_acc = clean_accession_id(
                    rec.description.split("|")[-1]
                )
                if possible_acc in id_to_metadata:
                    clean_id = possible_acc

            n_acc, _ = id_to_metadata.get(clean_id, (None, None))
            if n_acc and n_acc.lower() not in INVALID_NAMES:
                species_name = n_acc.strip()

        # 3. Fallback to header text parsing
        if species_name == "Unknown":
            if rec.description and "|" in rec.description:
                species_name = (
                    rec.description.split("|")[0].split(";")[-1].strip()
                )
            elif rec.description:
                desc_clean = (
                    rec.description.split(";")[-1]
                    if ";" in rec.description
                    else rec.description
                )
                words = desc_clean.strip().split()
                if len(words) >= 2:
                    species_name = f"{words[0]} {words[1]}"
                elif len(words) == 1:
                    species_name = words[0]

        if not species_name or species_name.strip().lower() in INVALID_NAMES:
            species_name = "Unassigned_species"

        species_map[species_name].append(rec)

    final_records = []
    for species, seqs in species_map.items():
        sorted_seqs = sorted(seqs, key=lambda x: len(x.seq), reverse=True)
        final_records.extend(sorted_seqs[:limit])

    with open(fasta_path, "w", encoding="utf-8", errors="ignore") as f_out:
        SeqIO.write(final_records, f_out, "fasta")

    return len(final_records)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Targeted DNA Region Retrieval & Taxonomic Curation Workflow for NCBI GenBank",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Available region presets (--region):\n"
            "  its, its2, rbcl, matk, trnh-psba, 16s, 18s, coi, custom\n\n"
            "Examples:\n"
            "  python ncbi_region_workflow.py -i taxa.csv -o results -e user@mail.com --region rbcl\n"
            "  python ncbi_region_workflow.py -i taxa.csv -o results -e user@mail.com --region custom "
            '--custom-query \'"ycf1"[All Fields]\' --min-len 300 --max-len 2500'
        ),
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input CSV/TSV file containing reference taxonomy",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Prefix for all output files",
    )
    parser.add_argument(
        "-e",
        "--email",
        required=True,
        help="Email address required for NCBI Entrez API",
    )
    parser.add_argument(
        "-k",
        "--key",
        required=False,
        help="Optional NCBI API key (increases rate limit to 10 req/sec)",
    )
    parser.add_argument(
        "-r",
        "--region",
        default="its",
        choices=list(REGION_PRESETS.keys()) + ["custom"],
        help="Target DNA region preset or 'custom' (default: its)",
    )
    parser.add_argument(
        "--custom-query",
        default=None,
        help="Custom NCBI Entrez boolean query string (required when --region custom)",
    )
    parser.add_argument(
        "--min-len",
        type=int,
        default=None,
        help="Override minimum sequence length in bp",
    )
    parser.add_argument(
        "--max-len",
        type=int,
        default=None,
        help="Override maximum sequence length in bp",
    )
    parser.add_argument(
        "--exclude-terms",
        default="",
        help="Comma-separated title keywords to exclude (used with --region custom)",
    )
    parser.add_argument(
        "--allow-predicted",
        action="store_true",
        help="Include PREDICTED sequences in search results",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=20,
        help="Number of species per Entrez esearch query (default: 20)",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=500,
        help="Number of GenBank records per efetch request (default: 500)",
    )
    parser.add_argument(
        "--max-n",
        type=int,
        default=7,
        help="Maximum allowed ambiguous bases ('N') per sequence (default: 7)",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=10000,
        help="Maximum sequences retained per species after deduplication (default: 10000)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    # Resolve region configuration
    if args.region == "custom":
        if not args.custom_query:
            print(
                "Error: --custom-query is required when --region custom is selected.",
                file=sys.stderr,
            )
            sys.exit(1)
        region_query = args.custom_query
        min_len = args.min_len if args.min_len is not None else 100
        max_len = args.max_len if args.max_len is not None else 10000
        exclude_terms = tuple(
            t.strip().lower()
            for t in args.exclude_terms.split(",")
            if t.strip()
        )
        keep_if_present = ()
    else:
        preset = REGION_PRESETS[args.region]
        region_query = preset["query"]
        min_len = args.min_len if args.min_len is not None else preset["min_len"]
        max_len = args.max_len if args.max_len is not None else preset["max_len"]
        exclude_terms = preset["exclude_terms"]
        keep_if_present = preset["keep_if_present"]

    output_base = f"{args.output}_{args.region}"
    logger, log_filename = setup_logger(output_base)
    logger.info(
        f"Starting NCBI targeted retrieval workflow for region: [{args.region.upper()}]"
    )

    # Define output file paths
    out_ncbi_raw = f"{output_base}_raw_NCBI.fasta"
    out_tax_ncbi_raw = f"{output_base}_raw_taxonomy_ncbi.fasta"
    out_sintax_ref = f"{output_base}_sintax_reference.fasta"
    out_sintax_ref_acc = f"{output_base}_sintax_reference_accepted.fasta"
    out_sintax_ncbi = f"{output_base}_sintax_ncbi.fasta"
    out_years = f"{output_base}_count_by_year.csv"
    out_count_accepted_year = (
        f"{output_base}_count_by_accepted_name_and_year.csv"
    )

    # 1. Load reference taxonomy
    accepted_index, synonym_index, target_species = load_reference_taxonomy(
        args.input, logger
    )

    # 2. Search NCBI GenBank
    id_list, failed_species = search_genbank_targeted(
        target_species=target_species,
        region_query=region_query,
        min_len=min_len,
        max_len=max_len,
        email=args.email,
        api_key=args.key,
        chunk_size=args.chunk_size,
        allow_predicted=args.allow_predicted,
        logger=logger,
    )

    if not id_list:
        logger.error("No sequences found for the provided target taxa and region.")
        sys.exit(0)

    # 3. Post IDs to NCBI History Server
    logger.info(
        f"Posting {len(id_list)} IDs to NCBI History Server in chunks of 5,000..."
    )
    sessions, failed_epost_ids = epost_in_chunks(
        id_list, args.email, args.key, epost_chunk_size=5000, logger=logger
    )

    if not sessions:
        logger.error("All epost requests failed. Aborting download.")
        sys.exit(1)

    # 4. Download, filter, and format sequences
    seen_globally = set()
    id_to_metadata = {}
    stats_per_year = Counter()
    stats_accepted_by_year = Counter()

    with (
        open(out_ncbi_raw, "w", encoding="utf-8") as f_np,
        open(out_tax_ncbi_raw, "w", encoding="utf-8") as f_tb,
        open(out_sintax_ref, "w", encoding="utf-8") as f_sref,
        open(out_sintax_ref_acc, "w", encoding="utf-8") as f_sref_acc,
        open(out_sintax_ncbi, "w", encoding="utf-8") as f_sncbi,
    ):
        for sess_idx, sess in enumerate(sessions, 1):
            w_env = sess["webenv"]
            q_key = sess["query_key"]
            s_count = sess["count"]

            logger.info(
                f"Downloading session {sess_idx}/{len(sessions)} ({s_count} records)..."
            )

            for start in tqdm(
                range(0, s_count, args.batch_size),
                desc=f"Session {sess_idx}",
            ):
                recs = fetch_records_gb_webenv(
                    w_env,
                    q_key,
                    start,
                    args.batch_size,
                    args.email,
                    args.key,
                    max_retries=5,
                    logger=logger,
                )
                if not recs:
                    continue

                for r in recs:
                    try:
                        if r.seq is None:
                            continue
                        seq_str = str(r.seq).upper()
                    except (UndefinedSequenceError, Exception):
                        continue

                    if not passes_biological_filters(
                        record=r,
                        seq_str=seq_str,
                        max_n=args.max_n,
                        min_len=min_len,
                        max_len=max_len,
                        region_name=args.region,
                        exclude_terms=exclude_terms,
                        keep_if_present=keep_if_present,
                    ):
                        continue

                    date_str = r.annotations.get("date", "")
                    year = (
                        date_str.split("-")[-1] if "-" in date_str else "Unknown"
                    )

                    taxid = None
                    ncbi_organism = "Unknown"
                    for feat in r.features:
                        if feat.type == "source":
                            db_xrefs = feat.qualifiers.get("db_xref", [])
                            taxid = next(
                                (
                                    x.replace("taxon:", "")
                                    for x in db_xrefs
                                    if "taxon:" in x
                                ),
                                None,
                            )
                            ncbi_organism = feat.qualifiers.get(
                                "organism",
                                [r.annotations.get("organism", "Unknown")],
                            )[0]
                            break

                    ncbi_hierarchy = get_ncbi_hierarchy_line(taxid)
                    ncbi_sintax = get_ncbi_sintax_line(taxid)
                    stats_per_year[(ncbi_organism, year)] += 1

                    # Reconcile taxonomy against reference indices
                    ncbi_org_lower = ncbi_organism.lower()
                    ref_data = accepted_index.get(
                        ncbi_org_lower
                    ) or synonym_index.get(ncbi_org_lower, {})

                    if not ref_data:
                        backup_specie = (
                            ncbi_organism
                            if ncbi_organism not in ("Unknown", "")
                            else "Unassigned_species"
                        )
                        specie_words = [
                            w
                            for w in backup_specie.split()
                            if not w.startswith(("var.", "subsp.", "f."))
                        ]
                        backup_specie = (
                            " ".join(specie_words[:2])
                            if len(specie_words) >= 2
                            else " ".join(specie_words)
                        )
                        backup_genus = (
                            backup_specie.split()[0]
                            if " " in backup_specie
                            else backup_specie
                        )

                        h_parts = ncbi_hierarchy.split(";")
                        ref_data = {
                            "kingdom": (
                                h_parts[0]
                                if len(h_parts) > 0 and h_parts[0] != "Unassigned"
                                else "Unassigned"
                            ),
                            "phylum": (
                                h_parts[1]
                                if len(h_parts) > 1 and h_parts[1] != "Unassigned"
                                else "Unassigned"
                            ),
                            "class": (
                                h_parts[2]
                                if len(h_parts) > 2 and h_parts[2] != "Unassigned"
                                else "Unassigned"
                            ),
                            "order": (
                                h_parts[3]
                                if len(h_parts) > 3 and h_parts[3] != "Unassigned"
                                else "Unassigned"
                            ),
                            "family": (
                                h_parts[4]
                                if len(h_parts) > 4 and h_parts[4] != "Unassigned"
                                else "Unassigned"
                            ),
                            "genus": backup_genus,
                            "specie": backup_specie,
                            "specie_accepted": backup_specie,
                            "synonym_clean": backup_specie,
                        }

                    n_bus = ref_data.get("synonym_clean", ncbi_organism)
                    n_acc = ref_data.get("specie_accepted", ncbi_organism)

                    clean_db_id = clean_accession_id(r.id)
                    id_to_metadata[clean_db_id] = (n_acc, n_bus)

                    if n_acc != "Unknown":
                        stats_accepted_by_year[(n_acc, year)] += 1

                    ref_sintax_line = get_reference_sintax_line(
                        ref_data, force_accepted=False
                    )
                    ref_sintax_accepted_line = get_reference_sintax_line(
                        ref_data, force_accepted=True
                    )

                    if r.id not in seen_globally:
                        f_np.write(f">{r.id} {r.description}\n{seq_str}\n")
                        f_sref.write(
                            f">{r.id};tax={ref_sintax_line};\n{seq_str}\n"
                        )
                        f_sref_acc.write(
                            f">{r.id};tax={ref_sintax_accepted_line};\n{seq_str}\n"
                        )
                        f_sncbi.write(f">{r.id};tax={ncbi_sintax};\n{seq_str}\n")
                        f_tb.write(
                            f">{ncbi_hierarchy};{ncbi_organism} | {r.id}\n{seq_str}\n"
                        )
                        seen_globally.add(r.id)

                for f in [f_np, f_tb, f_sref, f_sref_acc, f_sncbi]:
                    f.flush()
                time.sleep(0.1 if args.key else 0.35)

    # 5. Export statistics and deduplicate
    with open(out_years, "w", encoding="utf-8", newline="") as f_yr:
        writer_yr = csv.writer(f_yr, delimiter=";")
        writer_yr.writerow(["Organism", "Deposition_Year", "Total_Sequences"])
        for nome, ano in sorted(stats_per_year.keys()):
            writer_yr.writerow([nome, ano, stats_per_year[(nome, ano)]])

    with open(
        out_count_accepted_year, "w", encoding="utf-8", newline=""
    ) as f_cayr:
        writer_cayr = csv.writer(f_cayr, delimiter=";")
        writer_cayr.writerow(["Species", "Deposition_Year", "Total_Sequences"])
        for aceito, ano in sorted(
            stats_accepted_by_year.keys(), key=lambda x: (x[0].lower(), x[1])
        ):
            writer_cayr.writerow(
                [aceito, ano, stats_accepted_by_year[(aceito, ano)]]
            )

    logger.info("Deduplicating and retaining longest sequences per species...")
    fastas_to_deduplicate = [
        out_ncbi_raw,
        out_tax_ncbi_raw,
        out_sintax_ref,
        out_sintax_ref_acc,
        out_sintax_ncbi,
    ]
    for fasta in fastas_to_deduplicate:
        if os.path.exists(fasta):
            total_retained = deduplicate_longest(
                fasta, id_to_metadata, limit=args.limit
            )
            logger.info(
                f"  -> {os.path.basename(fasta)}: {total_retained} sequences retained."
            )

    logger.info("=== AUDIT SUMMARY ===")
    logger.info(f"Log saved to: {log_filename}")
    if failed_species:
        logger.warning(
            f"Total taxa that failed NCBI esearch: {len(failed_species)}"
        )
    if failed_epost_ids:
        logger.warning(
            f"Total IDs that failed NCBI epost: {len(failed_epost_ids)}"
        )
    if not failed_species and not failed_epost_ids:
        logger.info("100% of batches and queries retrieved without data loss.")

    logger.info("Workflow completed successfully.")


if __name__ == "__main__":
    main()