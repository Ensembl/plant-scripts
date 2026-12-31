#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Find Ensembl genomes or FTP annotations within an NCBI taxonomic group (M2)."""

import argparse
import csv
import json
import sys
import tarfile
import time
from pathlib import Path
from typing import Any

import requests

from ensembl import fetch_data, find_genomes


RELEASE_QUERY = """
query ($release: Float!) {
  genomes(by_keyword: {release_version: $release}) {
    genome_id assembly_accession scientific_name taxon_id release_number
  }
}
"""


def release_genomes(release: float) -> list[dict[str, Any]]:
    """Fetch a lightweight release catalogue, with two retries for transient failures."""
    for delay in (2, 4, None):
        try:
            return fetch_data(RELEASE_QUERY, {"release": release})["genomes"] or []
        except requests.HTTPError as error:
            if (
                delay is None
                or error.response is None
                or error.response.status_code not in {500, 502, 503, 504}
            ):
                raise
            problem = f"HTTP {error.response.status_code}"
        except (requests.Timeout, requests.ConnectionError) as error:
            if delay is None:
                raise
            problem = type(error).__name__
        print(f"GraphQL release query failed ({problem}); retrying in {delay} seconds", file=sys.stderr)
        time.sleep(delay)
    raise RuntimeError("GraphQL release query exhausted retries")


def within_taxon(taxon: int, root: int, parents: dict[int, int]) -> bool | None:
    """Return whether taxon descends from root, or None for missing nodes."""
    while taxon != root:
        parent = parents.get(taxon)
        if parent is None:
            return None
        if parent == taxon:
            return False
        taxon = parent
    return True


def load_taxonomy(archive: Path) -> tuple[dict[int, int], dict[int, int]]:
    """Read current parent IDs and merged-ID aliases from the NCBI taxdump."""
    with tarfile.open(archive, "r:gz") as taxdump:
        with taxdump.extractfile("nodes.dmp") as nodes:
            parents = {}
            for line in nodes:
                taxon, parent, _ = line.split(b"|", 2)
                parents[int(taxon)] = int(parent)
        with taxdump.extractfile("merged.dmp") as merged:
            aliases = {}
            for line in merged:
                old, current, _ = line.split(b"|", 2)
                aliases[int(old)] = int(current)
    return parents, aliases


def catalogue_rows(
    species: dict[str, Any], root: int, parents: dict[int, int], aliases: dict[int, int]
) -> tuple[set[tuple[int, str, str, str, str]], set[int]]:
    """Join manifest taxon IDs to the public NCBI taxonomy parent table."""
    rows = set()
    unknown = set()
    results = {}
    for organism in species.values():
        taxon = int(organism.get("species_taxonomy_id") or organism.get("taxid") or 0)
        if taxon not in results:
            results[taxon] = within_taxon(aliases.get(taxon, taxon), root, parents)
        if results[taxon] is None:
            unknown.add(taxon)
        if results[taxon]:
            for accession, assembly in organism["assemblies"].items():
                for provider, dates in assembly.get("genebuild_providers", {}).items():
                    for date in dates:
                        rows.add((taxon, accession, organism["scientific_name"], provider, date))
    return rows, unknown


def main() -> None:
    """Write a graph release or the FTP annotation catalogue as TSV."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("taxdump", type=Path, help="Downloaded NCBI taxdump.tar.gz")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path, help="Downloaded Ensembl species.json")
    source.add_argument("--release", type=float, help="GraphQL release_version, e.g. 2.0")
    source.add_argument("--graphql-json", type=Path, help="Saved response to a GraphQL release query")
    parser.add_argument("--taxon", type=int, default=33090)
    parser.add_argument("--assembly", help="Limit output to one versioned assembly accession")
    args = parser.parse_args()
    try:
        parents, aliases = load_taxonomy(args.taxdump)
        if args.taxon not in parents:
            raise ValueError(f"Taxon {args.taxon} is absent from NCBI nodes.dmp")
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        if args.manifest:
            with args.manifest.open() as handle:
                manifest = json.load(handle)
            print(f"Manifest updated {manifest['last_updated']}", file=sys.stderr)
            rows, unknown = catalogue_rows(manifest["species"], args.taxon, parents, aliases)
            writer.writerow(
                (
                    "species_taxonomy_id",
                    "assembly_accession",
                    "scientific_name",
                    "annotation_provider",
                    "annotation_date",
                )
            )
            writer.writerows(row for row in sorted(rows) if args.assembly is None or row[1] == args.assembly)
        else:
            if args.graphql_json:
                with args.graphql_json.open() as handle:
                    response = json.load(handle)
                if response.get("errors") or (response.get("data") or {}).get("genomes") is None:
                    raise ValueError("Saved GraphQL response contains errors or has no genomes")
                genomes = response["data"]["genomes"]
            elif args.assembly:
                genomes = [
                    g
                    for g in find_genomes(assembly_accession_id=args.assembly)
                    if g["release_number"] == args.release
                ]
            else:
                genomes = release_genomes(args.release)
            print(
                f"GraphQL: {len(genomes)} records before taxonomic filtering",
                file=sys.stderr,
            )
            unknown = set()
            membership = {}
            writer.writerow(
                (
                    "genome_uuid",
                    "assembly_accession",
                    "scientific_name",
                    "taxon_id",
                    "release_number",
                    "release_date",
                    "dataset_source",
                    "genebuild_version",
                    "genebuild_release_type",
                    "genebuild_name",
                )
            )
            for genome in genomes:
                taxon = int(genome["taxon_id"] or 0)
                if taxon not in membership:
                    membership[taxon] = within_taxon(aliases.get(taxon, taxon), args.taxon, parents)
                if membership[taxon] is None:
                    unknown.add(taxon)
                if not membership[taxon] or (args.assembly and genome["assembly_accession"] != args.assembly):
                    continue
                datasets = [d for d in genome.get("dataset") or [] if d["dataset_type"] == "genebuild"]
                for dataset in datasets or [{}]:
                    writer.writerow(
                        [
                            genome["genome_id"],
                            genome["assembly_accession"],
                            genome["scientific_name"],
                            genome["taxon_id"],
                            genome["release_number"],
                            genome.get("release_date"),
                            dataset.get("source"),
                            dataset.get("version"),
                            dataset.get("release_type"),
                            dataset.get("name"),
                        ]
                    )
        if unknown:
            print(
                f"Taxonomy unresolved for {len(unknown)} distinct IDs (0 indicates missing)", file=sys.stderr
            )
    except (
        OSError,
        KeyError,
        tarfile.TarError,
        requests.RequestException,
        RuntimeError,
        ValueError,
    ) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
