"""Build an APG IV-based Newick topological constraint tree from a FASTA file."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
from typing import Iterable


def read_fasta_taxa(fasta_path: Path) -> list[str]:
    """Read taxon identifiers from FASTA headers (first whitespace-delimited token)."""
    taxa: list[str] = []
    with fasta_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                header = line[1:].strip()
                if header:
                    taxa.append(header.split()[0])
    return taxa


def make_clade(items: Iterable[str]) -> str:
    """Format non-empty clade strings into a Newick node."""
    nodes = [item for item in items if item]
    if not nodes:
        return ""
    if len(nodes) == 1:
        return nodes[0]
    return f"({','.join(nodes)})"


def build_apg4_constraint(taxa: Iterable[str]) -> str:
    """Construct a Newick constraint tree following the APG IV backbone."""
    fam_to_tips: defaultdict[str, list[str]] = defaultdict(list)
    order_to_fams: defaultdict[str, set[str]] = defaultdict(set)

    for taxon in taxa:
        parts = taxon.split("_")
        if len(parts) < 2:
            raise ValueError(
                f"Expected '<Order>_<Family>_...' header format, got: {taxon!r}"
            )
        order, family = parts[0], parts[1]
        fam_to_tips[family].append(taxon)
        order_to_fams[order].add(family)

    fam_clades = {fam: make_clade(tips) for fam, tips in fam_to_tips.items()}

    def get_orders(orders: Iterable[str]) -> str:
        clades = [
            fam_clades[fam]
            for order in orders
            for fam in sorted(order_to_fams.get(order, ()))
        ]
        return make_clade(clades)

    outgroup = get_orders(["Araucariales"])

    magnoliids = make_clade([
        get_orders(["Piperales"]),
        make_clade([get_orders(["Canellales"]), get_orders(["Laurales"])]),
    ])

    monocots = make_clade([
        get_orders(["Liliales"]),
        get_orders(["Asparagales"]),
        make_clade([
            get_orders(["Arecales"]),
            get_orders(["Poales"]),
            make_clade([get_orders(["Commelinales"]), get_orders(["Zingiberales"])]),
        ]),
    ])

    basal_eudicots = make_clade([
        get_orders(["Ranunculales"]),
        get_orders(["Proteales"]),
    ])

    fabids = make_clade([
        get_orders(["Celastrales"]),
        get_orders(["Oxalidales"]),
        get_orders(["Malpighiales"]),
        get_orders(["Fabales"]),
        get_orders(["Rosales"]),
        get_orders(["Cucurbitales"]),
    ])
    malvids = make_clade([
        get_orders(["Geraniales"]),
        get_orders(["Myrtales"]),
        get_orders(["Brassicales"]),
        get_orders(["Malvales"]),
        get_orders(["Sapindales"]),
    ])
    superrosids = make_clade([
        get_orders(["Dilleniales"]),
        get_orders(["Vitales"]),
        make_clade([fabids, malvids]),
    ])

    gentianales = make_clade([
        fam_clades.get("Rubiaceae", ""),
        make_clade([
            fam_clades.get("Apocynaceae", ""),
            fam_clades.get("Loganiaceae", ""),
        ]),
    ])
    lamiids = make_clade([
        get_orders(["Boraginales"]),
        gentianales,
        get_orders(["Lamiales"]),
        get_orders(["Solanales"]),
    ])
    campanulids = make_clade([
        get_orders(["Aquifoliales"]),
        get_orders(["Asterales"]),
        make_clade([
            get_orders(["Cardiopteridales"]),
            get_orders(["Apiales"]),
            get_orders(["Dipsacales"]),
        ]),
    ])
    asterids = make_clade([
        get_orders(["Cornales"]),
        get_orders(["Ericales"]),
        make_clade([lamiids, campanulids]),
    ])
    superasterids = make_clade([
        get_orders(["Santalales"]),
        get_orders(["Caryophyllales"]),
        asterids,
    ])

    angiosperms = make_clade([
        magnoliids,
        make_clade([
            monocots,
            make_clade([basal_eudicots, make_clade([superrosids, superasterids])]),
        ]),
    ])

    root_children = [node for node in (outgroup, angiosperms) if node]
    if not root_children:
        raise ValueError("No valid taxa found to build the constraint tree.")
    if len(root_children) == 1:
        return f"{root_children[0]};"
    return f"({','.join(root_children)});"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate an APG IV Newick constraint tree from FASTA headers."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path("ITS_trimmed.fasta"),
        help="Input FASTA file (default: ITS_trimmed.fasta).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("constraint_apg4.tre"),
        help="Output Newick constraint file (default: constraint_apg4.tre).",
    )
    args = parser.parse_args()

    taxa = read_fasta_taxa(args.input)
    newick = build_apg4_constraint(taxa)

    args.output.write_text(f"{newick}\n", encoding="utf-8")
    print(f"Wrote {args.output} with {len(taxa)} taxa.")


if __name__ == "__main__":
    main()