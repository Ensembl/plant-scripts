#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Retrieve genomic FASTA for selected references in a C1 results table (C3)."""

import argparse
import csv
import sys

import requests

from ensembl import find_genomes, gene_sequence, get_gene, print_fasta


def main() -> None:
    """Resolve a reference assembly and stable gene ID before fetching each sequence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=argparse.FileType("r"), help="C1 TSV, or - for stdin")
    parser.add_argument("reference", nargs="+", help="One or more ref_assembly names from the C1 TSV")
    args = parser.parse_args()
    wanted = set(args.reference)

    try:
        rows = csv.DictReader(args.table, delimiter="\t")
        required = {"query_gene_stable_id", "ref_assembly", "ref_gene_stable_id"}
        if not required.issubset(rows.fieldnames or []):
            raise ValueError("Expected C1 columns: " + ", ".join(sorted(required)))
        pairs = set()
        queries = set()
        for row in rows:
            queries.add(row["query_gene_stable_id"])
            if row["ref_assembly"] in wanted:
                pairs.add((row["ref_assembly"], row["ref_gene_stable_id"]))
        if len(queries) > 1:
            raise ValueError("Supply C1 results for one query gene at a time")
        missing = wanted - {assembly for assembly, _ in pairs}
        if missing:
            raise ValueError(f"No C1 rows for {', '.join(sorted(missing))}")
        genomes = {}
        for assembly in sorted(wanted):
            matches = find_genomes(assembly_name=assembly)
            if len(matches) != 1:
                raise ValueError(
                    f"{assembly}: expected one genome, found {len(matches)}. Use G1 and R1 with a UUID."
                )
            genomes[assembly] = matches[0]
        for assembly, gene_id in sorted(pairs):
            genome = genomes[assembly]
            uuid = genome["genome_id"]
            gene = get_gene(uuid, gene_id)
            identifier = f"{gene['stable_id']}|assembly={genome['assembly_accession']}|genome={uuid}"
            print_fasta(identifier, gene_sequence(gene))
    except (OSError, requests.RequestException, RuntimeError, ValueError) as error:
        print(error, file=sys.stderr)
        raise SystemExit(1) from error


if __name__ == "__main__":
    main()
