#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Query Ensembl genomes and genes, and retrieve sequences with refget."""

import argparse
import csv
import gzip
import json
import sys
import textwrap
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests

GRAPHQL = "https://www.ensembl.org/data/graphql"
REFGET = "https://www.ensembl.org/data/refget/sequence/"
ASSEMBLY = "GCA_030347555.1"
COMMUNITY = "06c079ae-950f-4ff3-9d7c-9ee447a85471"
GENE = "gene22190"
GENOME_SUMMARY = """
    genome_id assembly_accession scientific_name taxon_id
    release_number is_reference
"""
GENOME_FIELDS = (
    GENOME_SUMMARY
    + """
    release_date
    assembly { name }
    dataset { name type dataset_type source version release_type }
"""
)
LOCATION = """
    stable_id symbol
    slice {
      region { name sequence { checksum } }
      location { start end }
      strand { value }
    }
    transcripts { stable_id }
"""
XREF = "external_references { accession_id name description source { name } }"
REFERENCES = f"""
    stable_id {XREF}
    transcripts {{
      stable_id {XREF}
      product_generating_contexts {{ product {{ stable_id {XREF} }} }}
    }}
"""
PRODUCTS = """
    transcripts {
      stable_id
      product_generating_contexts {
        product_type
        cdna { sequence { checksum } }
        cds { sequence { checksum } }
        product { stable_id type sequence { checksum } }
      }
    }
"""
EXONS = """
    stable_id
    transcripts {
      stable_id
      spliced_exons {
        index
        exon { stable_id slice { region { name } location { start end } strand { value } } }
      }
    }
"""
FAMILIES = """
    stable_id unversioned_stable_id
    transcripts {
      stable_id
      product_generating_contexts {
        product {
          stable_id type
          family_matches {
            relative_location { start end }
            sequence_family { accession_id name description source { name } }
          }
        }
      }
    }
"""
FLANK_LOCATION = """
    stable_id
    slice {
      region { name length sequence { checksum } }
      location { start end }
      strand { value }
    }
"""
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def fetch_data(query: str, variables: dict[str, Any] | None = None) -> dict[str, Any]:
    """Submit a GraphQL query and return its data.

    Args:
        query: GraphQL document.
        variables: Values for the document's variables.

    Returns:
        The GraphQL data object.

    Raises:
        requests.RequestException: The request failed.
        ValueError: The response was not valid JSON.
        RuntimeError: GraphQL reported errors or omitted its data.
    """
    response = requests.post(GRAPHQL, json={"query": query, "variables": variables or {}}, timeout=60)
    response.raise_for_status()
    result = response.json()
    if result.get("errors"):
        raise RuntimeError(json.dumps(result["errors"]))
    if not isinstance(result.get("data"), dict):
        raise RuntimeError("GraphQL response has no data object")
    return result["data"]


def find_genomes(*, details: bool = True, **keywords: str | float) -> list[dict[str, Any]]:
    """Retrieve genomes matching supported GraphQL search fields."""
    query = """
    query ($keywords: GenomeBySpecificKeywordInput!) {
      genomes(by_keyword: $keywords) { %s }
    }
    """ % (GENOME_FIELDS if details else GENOME_SUMMARY)
    return fetch_data(query, {"keywords": keywords})["genomes"] or []


def get_gene(genome_uuid: str, gene_id: str, fields: str = LOCATION) -> dict[str, Any]:
    """Retrieve a stable gene identifier within one annotation."""
    query = (
        """
    query ($genome: String!, $gene: String!) {
      gene(by_id: {genome_id: $genome, stable_id: $gene}) { %s }
    }
    """
        % fields
    )
    gene = fetch_data(query, {"genome": genome_uuid, "gene": gene_id})["gene"]
    if gene is None:
        raise RuntimeError(f"Gene {gene_id} was not found in genome {genome_uuid}")
    return gene


def fetch_sequence(checksum: str, interval: dict[str, int] | None = None) -> str:
    """Retrieve a complete refget sequence or a zero-based half-open interval."""
    response = requests.get(
        REFGET + quote(checksum, safe=":"), params=interval, headers={"Accept": "text/plain"}, timeout=60
    )
    response.raise_for_status()
    sequence = response.text.strip()
    if not sequence:
        raise RuntimeError(f"Empty refget sequence for {checksum}")
    return sequence


def gene_sequence(gene: dict[str, Any], genomic_orientation: bool = False) -> str:
    """Return the gene interval in transcriptional orientation by default."""
    region_slice = gene.get("slice")
    if not region_slice or not region_slice.get("location") or not region_slice.get("region"):
        raise RuntimeError("Gene has no genomic location")
    start, end = (region_slice["location"][key] for key in ("start", "end"))
    checksum = (region_slice["region"].get("sequence") or {}).get("checksum")
    if not checksum or not 1 <= start <= end:
        raise RuntimeError("Gene has no sequence checksum or has invalid coordinates")
    sequence = fetch_sequence(checksum, {"start": start - 1, "end": end})
    if len(sequence) != end - start + 1:
        raise RuntimeError(f"Expected {end - start + 1} bases, received {len(sequence)}")
    if not genomic_orientation:
        strand = (region_slice.get("strand") or {}).get("value")
        if strand == -1:
            return sequence.translate(COMPLEMENT)[::-1]
        if strand != 1:
            raise RuntimeError("Gene strand is unknown. Use --genomic-orientation for the region sequence.")
    return sequence


def go_annotations(xref_path: Path, gene: dict[str, Any]) -> list[dict[str, str]]:
    """Read GO xrefs for this gene from its annotation-specific Ensembl TSV."""
    columns = (
        "gene_stable_id",
        "transcript_stable_id",
        "protein_stable_id",
        "xref_id",
        "description",
        "db_name",
        "source",
    )
    identifiers = {gene["stable_id"], gene.get("unversioned_stable_id")}
    with gzip.open(xref_path, "rt", encoding="utf-8", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not set(columns).issubset(rows.fieldnames or []):
            raise ValueError("Expected Ensembl xref.tsv.gz columns")
        return [
            {key: row[key] for key in columns}
            for row in rows
            if row["gene_stable_id"] in identifiers and row["db_name"] == "GO"
        ]


def species_assemblies(name: str, taxon: str | None, manifest_path: Path | None) -> dict[str, dict[str, Any]]:
    """Group exact species matches in GraphQL or the FTP manifest by assembly accession."""
    assemblies: dict[str, dict[str, Any]] = {}
    if manifest_path is None:
        keywords = {"species_taxonomy_id": taxon} if taxon else {"scientific_name": name}
        for genome in find_genomes(**keywords):
            accession = genome["assembly_accession"]
            assembly = assemblies.setdefault(accession, {"genomes": []})
            assembly["name"] = (genome.get("assembly") or {}).get("name")
            assembly["genomes"].append(genome)
        return assemblies

    with manifest_path.open(encoding="utf-8") as source:
        manifest = json.load(source)
    print(f"Manifest updated {manifest['last_updated']}", file=sys.stderr)
    for organism in manifest["species"].values():
        organism_taxon = organism.get("species_taxonomy_id") or organism.get("taxid")
        if taxon is not None:
            match = str(organism_taxon) == taxon
        else:
            match = organism["scientific_name"].casefold() == name.casefold()
        if not match:
            continue
        for accession, record in organism["assemblies"].items():
            assembly = assemblies.setdefault(accession, {"name": record["name"], "annotations": []})
            for provider, dates in record.get("genebuild_providers", {}).items():
                for date in dates:
                    annotation = {"provider": provider, "date": date}
                    if annotation not in assembly["annotations"]:
                        assembly["annotations"].append(annotation)
    return assemblies


def flanking_sequences(gene: dict[str, Any], bases: int) -> list[tuple[str, str]]:
    """Return nonempty upstream and downstream flanks in transcriptional orientation.

    Args:
        gene: GraphQL gene with a region length, checksum and stranded location.
        bases: Maximum length of each flank.

    Returns:
        FASTA headers and sequences. Flanks are clipped to the region bounds.
    """
    region_slice = gene["slice"]
    if not region_slice:
        raise RuntimeError("Gene has no genomic location")
    region = region_slice["region"]
    start, end = (region_slice["location"][key] for key in ("start", "end"))
    strand = (region_slice.get("strand") or {}).get("value")
    checksum = (region.get("sequence") or {}).get("checksum")
    if not checksum or strand not in (-1, 1) or not 1 <= start <= end <= region["length"]:
        raise RuntimeError("Flanks require a valid stranded location and region checksum")

    left = (max(0, start - 1 - bases), start - 1)
    right = (end, min(region["length"], end + bases))
    upstream, downstream = (left, right) if strand == 1 else (right, left)
    records = []
    for label, (first, last) in [("upstream", upstream), ("downstream", downstream)]:
        if last == first:
            continue
        sequence = fetch_sequence(checksum, {"start": first, "end": last})
        if len(sequence) != last - first:
            raise RuntimeError(f"Unexpected sequence length for {label} flank")
        if strand == -1:
            sequence = sequence.translate(COMPLEMENT)[::-1]
        header = f"{gene['stable_id']}|{label}|{region['name']}:{first + 1}-{last}|strand={strand}"
        records.append((header, sequence))
    return records


def transcript_sequences(gene: dict[str, Any], genome_uuid: str) -> list[tuple[str, str]]:
    """Retrieve available cDNA, CDS and protein sequences for each transcript."""
    records = {}
    for transcript in gene.get("transcripts") or []:
        transcript_id = transcript["stable_id"]
        for context in transcript.get("product_generating_contexts") or []:
            for key, label in [("cdna", "cdna"), ("cds", "cds"), ("product", "protein")]:
                feature = context.get(key) or {}
                if key == "product" and (feature.get("type") or "").lower() not in {"protein", "polypeptide"}:
                    continue
                checksum = (feature.get("sequence") or {}).get("checksum")
                if not checksum:
                    continue
                identifier = feature.get("stable_id") or transcript_id
                header = f"{identifier}|{label}|transcript={transcript_id}|genome={genome_uuid}|{checksum}"
                if header not in records:
                    records[header] = fetch_sequence(checksum)
    return list(records.items())


def print_fasta(identifier: str, sequence: str) -> None:
    """Print one FASTA record with 60 characters per sequence line."""
    print(f">{identifier}")
    print(textwrap.fill(sequence, width=60))


def main() -> None:
    """Run the genome, gene and sequence recipes from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="recipe", required=True)
    search = commands.add_parser("M1")
    criteria = search.add_mutually_exclusive_group()
    criteria.add_argument("--assembly")
    criteria.add_argument("--species")
    species = commands.add_parser("M3")
    species_query = species.add_mutually_exclusive_group()
    species_query.add_argument("--species")
    species_query.add_argument("--taxon", help="Exact NCBI species taxonomy ID")
    species.add_argument("--manifest", type=Path, help="Use a downloaded FTP species.json catalogue")
    for name in ["G1", "G2", "G3", "G4", "R1", "R2", "R3"]:
        command = commands.add_parser(name)
        command.add_argument("--genome", default=COMMUNITY, help="Ensembl genome UUID")
        command.add_argument("--gene", default=GENE, help="Stable gene identifier")
        if name == "R1":
            command.add_argument("--genomic-orientation", action="store_true")
        if name == "G4":
            command.add_argument("--xref", type=Path, help="Verified xref.tsv.gz for the selected annotation")
        if name == "R3":
            command.add_argument("--bases", type=int, default=100, help="Maximum length per flank")
    args = parser.parse_args()
    if args.recipe == "R3" and args.bases < 1:
        parser.error("--bases must be positive")

    try:
        if args.recipe == "M1":
            keywords = (
                {"scientific_name": args.species}
                if args.species
                else {"assembly_accession_id": args.assembly or ASSEMBLY}
            )
            print(json.dumps(find_genomes(**keywords), indent=2))
            return
        if args.recipe == "M3":
            name = args.species or "Lablab purpureus"
            assemblies = species_assemblies(name, args.taxon, args.manifest)
            print(json.dumps(assemblies, indent=2, sort_keys=True))
            return
        fields = {"G2": REFERENCES, "G3": EXONS, "G4": FAMILIES, "R2": PRODUCTS, "R3": FLANK_LOCATION}.get(
            args.recipe, LOCATION
        )
        gene = get_gene(args.genome, args.gene, fields)
        if args.recipe == "R1":
            print_fasta(
                f"{gene['stable_id']}|genome={args.genome}", gene_sequence(gene, args.genomic_orientation)
            )
        elif args.recipe == "R2":
            sequences = transcript_sequences(gene, args.genome)
            if not sequences:
                print("No transcript sequences were available", file=sys.stderr)
            for identifier, sequence in sequences:
                print_fasta(identifier, sequence)
        elif args.recipe == "R3":
            sequences = flanking_sequences(gene, args.bases)
            if not sequences:
                print("No flanking sequence within this assembly region", file=sys.stderr)
            for identifier, sequence in sequences:
                print_fasta(f"{identifier}|genome={args.genome}", sequence)
        else:
            if args.recipe == "G4" and args.xref:
                gene["go_annotations"] = go_annotations(args.xref, gene)
            print(json.dumps(gene, indent=2))
    except (OSError, requests.RequestException, RuntimeError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
