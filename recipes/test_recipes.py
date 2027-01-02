# SPDX-License-Identifier: Apache-2.0
"""Offline regression tests for the chapter recipes."""

import gzip
import json
import unittest
from pathlib import Path
from subprocess import CalledProcessError, run
from tempfile import TemporaryDirectory
from unittest.mock import Mock, patch

import requests

from ensembl import fetch_data, flanking_sequences, gene_sequence, go_annotations, transcript_sequences
from taxonomy import catalogue_rows, release_genomes, within_taxon

HERE = Path(__file__).resolve().parent


class GraphQLTests(unittest.TestCase):
    """Exercise HTTP and GraphQL errors separately."""

    @patch("ensembl.requests.post")
    def test_graphql_error_at_http_200(self, post: Mock) -> None:
        post.return_value.json.return_value = {"data": None, "errors": [{"message": "bad query"}]}
        with self.assertRaisesRegex(RuntimeError, "bad query"):
            fetch_data("{ unknown }")
        post.return_value.raise_for_status.assert_called_once()

    @patch("ensembl.requests.post")
    def test_http_failure(self, post: Mock) -> None:
        post.return_value.raise_for_status.side_effect = requests.HTTPError("503")
        with self.assertRaises(requests.HTTPError):
            fetch_data("{ version }")
        post.return_value.json.assert_not_called()


class ReleaseCatalogueTests(unittest.TestCase):
    """Check that only transient release requests are retried."""

    @patch("taxonomy.time.sleep")
    @patch("taxonomy.fetch_data")
    def test_retries_transient_http_error(self, fetch: Mock, sleep: Mock) -> None:
        response = requests.Response()
        response.status_code = 500
        fetch.side_effect = [requests.HTTPError(response=response), {"genomes": [{"genome_id": "genome"}]}]
        self.assertEqual(release_genomes(2.0), [{"genome_id": "genome"}])
        self.assertEqual(fetch.call_count, 2)
        sleep.assert_called_once_with(2)

    @patch("taxonomy.time.sleep")
    @patch("taxonomy.fetch_data", side_effect=requests.Timeout)
    def test_limits_requests_after_repeated_timeouts(self, fetch: Mock, sleep: Mock) -> None:
        with self.assertRaises(requests.Timeout):
            release_genomes(2.0)
        self.assertEqual(fetch.call_count, 3)
        self.assertEqual([call.args for call in sleep.call_args_list], [(2,), (4,)])

    @patch("taxonomy.time.sleep")
    @patch("taxonomy.fetch_data", side_effect=RuntimeError("GraphQL validation error"))
    def test_graphql_error_is_not_retried(self, fetch: Mock, sleep: Mock) -> None:
        with self.assertRaisesRegex(RuntimeError, "GraphQL validation error"):
            release_genomes(2.0)
        fetch.assert_called_once()
        sleep.assert_not_called()


class RefgetTests(unittest.TestCase):
    """Check coordinate conversions, strand and missing products."""

    def setUp(self) -> None:
        self.gene = {
            "slice": {
                "location": {"start": 2, "end": 9},
                "region": {"sequence": {"checksum": "example"}},
                "strand": {"value": -1},
            }
        }

    @patch("ensembl.fetch_sequence", return_value="ARYSWKMB")
    def test_inclusive_coordinates_and_reverse_complement(self, refget: Mock) -> None:
        self.assertEqual(gene_sequence(self.gene), "VKMWSRYT")
        refget.assert_called_once_with("example", {"start": 1, "end": 9})
        self.assertEqual(gene_sequence(self.gene, genomic_orientation=True), "ARYSWKMB")

    @patch("ensembl.fetch_sequence", return_value="A")
    def test_short_response_fails(self, refget: Mock) -> None:
        with self.assertRaisesRegex(RuntimeError, "Expected 8 bases"):
            gene_sequence(self.gene)

    @patch("ensembl.fetch_sequence", return_value="AUG")
    def test_cdna_with_no_protein(self, refget: Mock) -> None:
        gene = {
            "transcripts": [
                {"stable_id": "empty", "product_generating_contexts": []},
                {
                    "stable_id": "rna1",
                    "product_generating_contexts": [
                        {"cdna": {"sequence": {"checksum": "abc"}}, "cds": None, "product": None}
                    ],
                },
            ]
        }
        self.assertEqual(
            transcript_sequences(gene, "uuid"), [("rna1|cdna|transcript=rna1|genome=uuid|abc", "AUG")]
        )
        refget.assert_called_once_with("abc")

    @patch("ensembl.fetch_sequence", side_effect=["AG", "CGT"])
    def test_negative_flanks_clip_to_region_and_reverse_complement(self, refget: Mock) -> None:
        gene = {
            "stable_id": "example",
            "slice": {
                "location": {"start": 5, "end": 8},
                "region": {"name": "chr1", "length": 10, "sequence": {"checksum": "abc"}},
                "strand": {"value": -1},
            },
        }
        upstream, downstream = flanking_sequences(gene, 3)
        self.assertEqual(upstream, ("example|upstream|chr1:9-10|strand=-1", "CT"))
        self.assertEqual(downstream, ("example|downstream|chr1:2-4|strand=-1", "ACG"))
        self.assertEqual(refget.call_args_list[0].args, ("abc", {"start": 8, "end": 10}))
        self.assertEqual(refget.call_args_list[1].args, ("abc", {"start": 1, "end": 4}))


class GeneOntologyTests(unittest.TestCase):
    """Check xref filtering when FTP identifiers omit version suffixes."""

    def test_uses_versioned_or_unversioned_gene_id_and_go_database(self) -> None:
        content = (
            "gene_stable_id\ttranscript_stable_id\tprotein_stable_id\txref_id\tdescription\tdb_name\tsource\n"
            "gene1\ttx1\tpep1\tGO:0005515\tprotein binding\tGO\tInterPro:example:IEA\n"
            "gene1\ttx1\tpep1\tother1\tother label\tOtherDB\t\n"
            "gene2\ttx2\tpep2\tGO:0005515\tprotein binding\tGO\t\n"
        )
        with TemporaryDirectory() as tmp:
            xrefs = Path(tmp) / "xref.tsv.gz"
            with gzip.open(xrefs, "wt", encoding="utf-8") as handle:
                handle.write(content)
            annotations = go_annotations(xrefs, {"stable_id": "gene1.1", "unversioned_stable_id": "gene1"})
        self.assertEqual([row["xref_id"] for row in annotations], ["GO:0005515"])


class CatalogueTests(unittest.TestCase):
    """Check ancestry and the assembly/annotation split."""

    def test_taxonomy_joins_on_species_taxon_and_resolves_merged_ids(self) -> None:
        species = {
            "plant": {
                "scientific_name": "Example sp.",
                "taxid": 91,
                "species_taxonomy_id": 10,
                "assemblies": {"GCA_000000001.1": {"genebuild_providers": {"community": {"2025_05": {}}}}},
            },
            "unresolved": {"taxid": 92},
        }
        parents = {1: 1, 33090: 1, 11: 33090}
        self.assertFalse(within_taxon(1, 33090, parents))
        rows, unresolved = catalogue_rows(species, 33090, parents, {10: 11})
        self.assertEqual(rows, {(10, "GCA_000000001.1", "Example sp.", "community", "2025_05")})
        self.assertEqual(unresolved, {92})

    def test_manifest_paths_preserve_scope_and_missing_assembly_fails(self) -> None:
        assembly = {
            "assembly": {"files": {"genome_sequences": {"chr.tsv.gz": "genome/chr.tsv.gz"}}},
            "genebuild_providers": {
                "community": {
                    "2025_05": {
                        "paths": {"genebuild": {"files": {"annotations": {"genes.gz": "geneset/genes.gz"}}}}
                    }
                }
            },
        }
        with TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "species.json"
            manifest.write_text(json.dumps({"species": {"plant": {"assemblies": {"GCA": assembly}}}}))
            result = run([HERE / "ftp.sh", "F1", "GCA", manifest], check=True, capture_output=True, text=True)
            self.assertIn("-\t-\tgenome_sequences\tchr.tsv.gz\tgenome/chr.tsv.gz\n", result.stdout)
            self.assertIn("community\t2025_05\tannotations\tgenes.gz\tgeneset/genes.gz\n", result.stdout)
            with self.assertRaises(CalledProcessError):
                run([HERE / "ftp.sh", "F1", "missing", manifest], check=True, capture_output=True)


if __name__ == "__main__":
    unittest.main()
