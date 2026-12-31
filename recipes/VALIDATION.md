# Unified Ensembl recipe validation

Validation date for all recipes was **2026-12-31 (UTC)**. Commands below were
run from `recipes`. In these commands, `v` is the scratch
directory `/tmp/plant-recipes-validation`. The live Ensembl FTP manifest
reported `last_updated=2026-12-09T06:01:21.193613`. The input taxonomy was the
public NCBI taxdump downloaded on the validation date.

## M1 · Genome identity — passed

Script [ensembl.py](ensembl.py). Source [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ensembl.py M1 > "$v/live-m1.json"
./ensembl.py M1 --species 'Lablab purpureus' > "$v/live-m1-name.json"
```

Both searches returned the same two genome UUIDs for `GCA_030347555.1`,
`Lablab purpureus`, taxon `35936`. GraphQL reported `release_number=2.0`,
`release_date=2026-07-30`, and `is_reference=false` for both. The two
genebuild records reported `release_type=partial`.

| Genome UUID | GraphQL genebuild version | FTP annotation |
| --- | --- | --- |
| `06c079ae-950f-4ff3-9d7c-9ee447a85471` | `2025-05` | `community_lablab_gsc/2025_05` |
| `f2913a6c-baed-4481-81c1-3763d39590c4` | `ENS01` | `ensembl/2025_10` |

Use the exact keyword `assembly_accession_id` for the input and
`assembly_accession` for the result. The website accession shortcut follows
website routing, while the tested GraphQL flag was false for both genomes.
Use the explicit UUID to avoid ambiguity. The gene lookups in G1 independently
confirmed that the expected example genes resolve in their respective genomes.

## M2 · Viridiplantae — primary FTP catalogue passed

Script [taxonomy.py](taxonomy.py). Sources [Ensembl GraphQL](https://www.ensembl.org/data/graphql),
[Ensembl FTP manifest](https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json) and
[NCBI taxonomy dump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz).

```bash
./taxonomy.py "$v/taxdump.tar.gz" --manifest "$v/species.json" > "$v/final-review/m2.tsv"
```

The FTP join found 628 annotation rows, 615 distinct assembly accessions and
422 distinct species taxonomy IDs for descendants of 33090. For Lablab
the two scoped GraphQL rows supplied UUIDs, release details and genebuild
versions. The FTP catalogue supplies provider and date, while its entries
carry no genome UUID.

### Optional GraphQL retrieval

```bash
./taxonomy.py "$v/taxdump.tar.gz" --release 2.0 --assembly GCA_030347555.1 > "$v/live-m2-lablab.tsv"
./taxonomy.py "$v/taxdump.tar.gz" --release 2.0 > "$v/final-m2-release.tsv"
./taxonomy.py "$v/taxdump.tar.gz" --graphql-json "$v/release.json" > "$v/final-review/m2-graph.tsv"
```

Live introspection showed `species_taxonomy_id` and `release_version` as search
inputs. Exact taxon 35936 returned Lablab genomes while 33090 returned
`GENOME_NOT_FOUND`. The lightweight release 2.0 probe returned 8,173
unfiltered records. Queries including annotation datasets across the release
returned HTTP 500, so the executable fetches detailed genebuild records only
when scoped to an assembly. The direct release-wide CLI call returned HTTP 500
on repeat attempts. The saved lightweight public response was processed with
`--graphql-json` and yielded 549 green plant genome UUIDs, 548 distinct
assembly accessions and 384 distinct taxonomy IDs. The GraphQL result is
scoped to release 2.0, while the manifest reflects the downloadable file
catalogue. The counts measure different coverage and use different units.

The taxonomy join follows parent links in public `nodes.dmp` and resolves
merged IDs using `merged.dmp`. It reports unresolved IDs. Neither catalogue
recreates the historical release 41 snapshot. The reviewed manuscript should
give its release 41 counts and figures an explicit historical provenance.
Current release and manifest counts can change independently.

## F1 · Public file discovery — passed

Script [ftp.sh](ftp.sh). Sources [FTP root](https://ftp.ebi.ac.uk/pub/ensemblorganisms/),
[manifest](https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json) and
[FTP README](https://ftp.ebi.ac.uk/pub/ensemblorganisms/README.md).

```bash
./ftp.sh F1 GCA_030347555.1 "$v/species.json" > "$v/live-f1.tsv"
```

`species.json` is the public manifest listed at the FTP root. All recipes and
examples use this filename. The operative paths are
`.species[].assemblies[accession].assembly.files` and
`.species[].assemblies[accession].genebuild_providers[provider][date].paths`.
The script listed four assembly-level files and nine files per Lablab
annotation in this snapshot. For example, `unmasked.fa.bgz` was listed at
assembly level although its path points into `ensembl/2025_10/genome/`.
The community GFF3 path is
`GCA/030/347/555/1/community_lablab_gsc/2025_05/geneset/genes.gff3.bgz`.

## F2 · Optional file selection and verified download — passed on small files

Script [ftp.sh](ftp.sh). Source [Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/).

```bash
./ftp.sh F2 GCA_030347555.1 community_lablab_gsc 2025_05 "$v/downloads" "$v/species.json" chromosomes.tsv.gz genes.gff3.bgz > "$v/live-f2.tsv"
```

Downloaded the 249-byte `chromosomes.tsv.gz` and the 3.8 MiB community GFF3
and checked each against its directory's actual `md5sum.txt` with GNU
`md5sum`. The checksum rows use the basename and a 32-hexadecimal digest.
The full FASTA transfer was omitted to keep testing small. Its path and
checksum entry were present. The snippets also document the macOS equivalent.
Some index files appear in directory checksums but were absent from the
manifest. F1 lists manifest contents.

## G1 · Gene and transcripts — passed

Script [ensembl.py](ensembl.py). Source [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ensembl.py G1 > "$v/live-g1.json"
./ensembl.py G1 --genome f2913a6c-baed-4481-81c1-3763d39590c4 --gene ENSHZHG00000026604 > "$v/live-alt-g1.json"
```

The defaults select the community UUID and `gene22190`. Representative
GraphQL data follows. The alternative query returned `ENSHZHG00000026604.1`.

```json
{
  "stable_id": "gene22190",
  "symbol": null,
  "slice": {
    "region": {"name": "CM059261.1", "sequence": {"checksum": "b7db57f62d01c16608b1a56c0502935c"}},
    "location": {"start": 34859893, "end": 34865672},
    "strand": {"value": -1}
  },
  "transcripts": [{"stable_id": "mRNA22190"}]
}
```

## G2 · External references — passed

Script [ensembl.py](ensembl.py). Source [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ensembl.py G2 > "$v/live-g2.json"
./ensembl.py G2 --genome 3edf686b-9125-455c-9192-f3c42db1a5c4 --gene Os01g0106700 > "$v/final-review/g2-rice.json"
```

The community gene, transcript and product returned `external_references: []`.
The rice C1 target returned
`{"accession_id":"Os01g0106700","name":"Os01g0106700","source":{"name":"Rice Pan Gene Identifiers"}}`.
G4 separately demonstrates plant protein family, domain and GO annotations.
Query the actual fields `accession_id`, `name` and `source.name`.

## R1 · Genomic interval — passed

Script [ensembl.py](ensembl.py). Sources [GraphQL](https://www.ensembl.org/data/graphql)
and [Ensembl refget](https://www.ensembl.org/data/refget/sequence/).

```bash
./ensembl.py R1 > "$v/live-r1.fa"
./ensembl.py R1 --genomic-orientation > "$v/live-r1-genomic.fa"
curl -fsSL --max-time 25 'https://www.ensembl.org/data/refget/sequence/b7db57f62d01c16608b1a56c0502935c?start=34859892&end=34859893' -o "$v/r1-first-base"
```

For community gene `gene22190`, GraphQL interval `34859893–34865672`
maps to refget `start=34859892&end=34865672`. The FASTA has 5,780 bases.
The one-base refget request returned `T`, matching the genomic-orientation
FASTA's first base. Both orientations were retrieved and the negative-strand
example was reverse-complemented in the default output. Use consistent
location variable names and the full IUPAC complement in the manuscript.

## R2 · Transcript and protein FASTA — passed

Script [ensembl.py](ensembl.py). Sources [GraphQL](https://www.ensembl.org/data/graphql)
and [Ensembl refget](https://www.ensembl.org/data/refget/sequence/).

```bash
./ensembl.py R2 > "$v/live-r2.fa"
```

For community transcript `mRNA22190`, the full refget responses gave:

| Record | Checksum | Length |
| --- | --- | ---: |
| cDNA | `0a48b01c4c27b84bdd76510d7fefa49a` | 2280 nt |
| CDS | `8fe3e88f3cd4f252cc29ddfbdcbbcf7d` | 1386 nt |
| Protein `cds:mRNA22190` | `fa83662fb623d39dbd1ed29d64e3914a` | 461 aa |

The protein's stable ID begins with `cds:`. Use `product.type` to
classify it. The offline regression test covers missing CDS and protein.

## C1 · Homology Annotation predictions — passed

Script [ftp.sh](ftp.sh). Sources [Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/)
and [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ftp.sh C1 GCA_030347555.1 ensembl 2025_10 ENSHZHG00000026604 "$v/species.json" > "$v/final-review/lablab-homology.tsv"
awk -F '\t' 'NR == 1 || $2 == "MedtrA17_4.0" || $2 == "IRGSP-1.0"' "$v/final-review/lablab-homology.tsv"
```

The alternative annotation's manifest path is
`GCA/030/347/555/1/ensembl/2025_10/homology/2025_12_23/homology.tsv.gz`.
C1 checked the checksum from the same directory. The TSV header is shown
below with spaces for readability.

```text
ref_species  ref_assembly  query_species  query_assembly  ref_gene_stable_id  ref_gene_name  query_gene_stable_id  query_gene_name  homology_type  query_perc_id  query_perc_cov
```

The 29 query hits included 27 reciprocal best hits (`homolog_rbbh`) and
two best hits (`homolog_bbh`). Two reciprocal hits were selected:

| Reference assembly name | Gene ID | Query identity | Query coverage |
| --- | --- | ---: | ---: |
| `MedtrA17_4.0` (*Medicago truncatula*) | `MTR_3g077860` | 80% | 100% |
| `IRGSP-1.0` (*Oryza sativa*, Japonica Group) | `Os01g0106700` | 49% | 100% |

The TSV supplies assembly names and stable IDs. C3 uses public GraphQL to
resolve the assembly names and retrieves the corresponding sequences via
refget. The community Lablab dataset was also verified earlier and returned
five rows for `gene22190`. HOGs are a separate planned analysis.

## C2 · HAL metadata and coordinate translation

Script [hal.sh](hal.sh). Sources [central Ensembl HAL repository](https://ftp.ensembl.org/pub/misc/compara/multi/hal_files/)
and [HAL tools](https://github.com/ComparativeGenomicsToolkit/hal).

### Validated barley metadata retrieval

```bash
./hal.sh metadata "$v/final-review/barley" > "$v/final-review/c2.txt"
```

The assembly TSV contained 77 rows plus a header (`hal_genome`, `accession`,
`comments`). The alignment metadata identified a Minigraph-Cactus alignment
dated 2026-06-14, at 131,456,900,854 bytes (about 122 GiB). The SHA-512 sidecar
was available. The Barke chromosome inventory listed `OX459902.1` with
517,902,124 bases.

### Validated synthetic coordinate translation

The following commands ran using the HAL 2.2 tools packaged with Cactus 3.3.0.
The MAF is a deliberately tiny synthetic alignment with a three-base offset.

```bash
cat > "$v/tiny.maf" <<'EOF'
##maf version=1

a score=0
s TestSource.chrA 0 12 + 12 ACGTACGTACGT
s TestTarget.chrB 3 12 + 15 ACGTACGTACGT

EOF
maf2hal "$v/tiny.maf" "$v/tiny.hal"
printf 'chrA\t2\t6\tfeature\n' > "$v/tiny.bed"
./hal.sh lift "$v/tiny.hal" TestSource "$v/tiny.bed" TestTarget "$v/tiny-lifted.bed"
cat "$v/tiny-lifted.bed"
```

`halStats` reported `TestSource TestTarget`. The output BED contained
`chrB  5  9  feature`. The final review reran the lift-over and matched this output.

### Unexecuted barley coordinate translation

The full 77-way HAL file was never downloaded. The manuscript illustrates a
Barke-to-Bowman lift-over using the verified assembly metadata and a Barke
assembly sequence accession. The corresponding sequence name inside the HAL
and the actual barley lift-over result remain unverified.

## Offline checks

```bash
python3 -m unittest -v
ruff check ensembl.py taxonomy.py homologs.py test_recipes.py
ruff format --check --line-length 110 ensembl.py taxonomy.py homologs.py test_recipes.py
bash -n ftp.sh
bash -n hal.sh
```

The final review passed all nine offline tests, Ruff lint and formatting,
shell syntax checks, and the legacy test driver's Perl syntax check.
The documented Python and Bash blocks parsed successfully. The current
`species.json` URL and the small F2/F3 transfers were rechecked, along with
F1/F4 discovery, G1–G4, R1–R3, M1/M3, the plant C1/C3 examples, and barley
metadata retrieval and summary. The small F2 GFF3 matched both the GNU and
macOS MD5 checks.

## Additional recipes

The following checks ran on **2026-12-31 (UTC)** with the same scratch
directory `v` and public manifest as above.

### M3 · Species assemblies and alternative annotations

Script [ensembl.py](ensembl.py). Sources [GraphQL](https://www.ensembl.org/data/graphql)
and [FTP manifest](https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json).

```bash
./ensembl.py M3 --species 'Hordeum vulgare subsp. vulgare' > "$v/add-m3.json"
./ensembl.py M3 --species 'Hordeum vulgare subsp. vulgare' --manifest "$v/species.json" > "$v/add-m3-manifest.json"
./ensembl.py M3 > "$v/add-m3-lablab.json"
```

Passed. The exact barley scientific name returned eight assembly records from
each catalogue in this test. For example, GraphQL reported
`GCA_949782835.1` (`Hvulgare_cv_Barke_BPGv2`). Lablab returned one
versioned assembly with two Ensembl genome UUIDs. The tested barley
`species_taxonomy_id: "112509"` probe returned `GENOME_NOT_FOUND` even though
the scientific-name search succeeded. The exact species name and the FTP
manifest are useful when GraphQL cannot resolve the taxon key. The 77-way HAL
assembly list describes the alignment inputs and has a different scope.

### F3 · Batch file download

Script [ftp.sh](ftp.sh). Source [Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/).

```bash
printf '%s\t%s\t%s\t%s\n' GCA_030347555.1 community_lablab_gsc 2025_05 chromosomes.tsv.gz GCA_949782835.1 community_ipk 2024_05 chromosomes.tsv.gz > "$v/add-f3-alternate.tsv"
bash -x ./ftp.sh F3 "$v/add-f3-alternate.tsv" "$v/add-f3" "$v/species.json" > "$v/add-f3-verified.tsv" 2> "$v/add-f3-trace"
```

Passed. The batch checksum-verified the two chromosome inventories and
wrote them into separate output directories. The Lablab inventory comes
from the assembly-level path under `ensembl/2025_10/genome/`, as listed in
the manifest. A previous Barke and Bowman attempt encountered an intermittent
connection failure.

### F4 · Variation dataset discovery

Script [ftp.sh](ftp.sh). Source [FTP manifest](https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json).

```bash
./ftp.sh F4 GCA_001433935.1 "$v/species.json" > "$v/add-f4.tsv"
```

Passed. The rice assembly listed two distinct `variation_data` rows for
provider `community_rapdb`. The annotation dates are `2019_06` and
`2024_12`, and the paths end in `variation/2023_10_18/variation.vcf.gz`
and `variation/2026_08_25/variation.vcf.gz`, respectively. The test used
manifest metadata only. No VCF transfer was needed.

### G3 · Gene structure and exon coordinates

Script [ensembl.py](ensembl.py). Source [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ensembl.py G3 > "$v/add-g3.json"
```

Passed. Community gene `gene22190` returned six indexed exons for
`mRNA22190`. Exon 1, `mRNA22190-E1`, spans `34864062–34865672` on
`CM059261.1`, strand −1. The coordinates are genomic and one-based inclusive.
In this example, transcript exon order runs from higher to lower genomic
coordinates.

### G4 · Protein matches and Gene Ontology terms

Script [ensembl.py](ensembl.py), with [ftp.sh](ftp.sh) for download.
Sources [Ensembl GraphQL](https://www.ensembl.org/data/graphql) and
[Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/).

```bash
./ftp.sh F2 GCA_030347555.1 ensembl 2025_10 "$v/add-g4" "$v/species.json" xref.tsv.gz
./ensembl.py G4 --genome f2913a6c-baed-4481-81c1-3763d39590c4 --gene ENSHZHG00000026604 --xref "$v/add-g4/xref.tsv.gz" > "$v/add-g4.json"
```

Passed. GraphQL returned PANTHER family `PTHR37079` and Pfam domains
including `PF00454` for the alternative Lablab gene
`ENSHZHG00000026604.1`. The checksum-verified TSV returned 20 GO xref rows
across the gene's transcript products, including `GO:0004674` with InterPro
IEA assignments. GO rows come from the annotation-specific FTP xrefs.
The same protein products returned empty GraphQL external-reference lists
in the schema probe.

### R3 · Gene flanking sequences

Script [ensembl.py](ensembl.py). Sources [GraphQL](https://www.ensembl.org/data/graphql)
and [refget](https://www.ensembl.org/data/refget/sequence/).

```bash
./ensembl.py R3 --bases 100 > "$v/add-r3.fa"
```

Passed. For the reverse-strand community gene `gene22190`, the output
contained 100 bases upstream at `CM059261.1:34865673–34865772` and 100 bases
downstream at `CM059261.1:34859793–34859892`, both in transcriptional
orientation. An offline test covers region-boundary clipping.

### C3 · Homologous gene sequences for selected references

Scripts [ftp.sh](ftp.sh) and [homologs.py](homologs.py).
Sources [Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/),
[GraphQL](https://www.ensembl.org/data/graphql) and [refget](https://www.ensembl.org/data/refget/sequence/).

```bash
./ftp.sh C1 GCA_030347555.1 ensembl 2025_10 ENSHZHG00000026604 "$v/species.json" > "$v/final-review/lablab-homology.tsv"
./homologs.py "$v/final-review/lablab-homology.tsv" MedtrA17_4.0 IRGSP-1.0 > "$v/final-review/homologs.fa"
```

Passed. For the alternative Lablab gene, the selected reference predictions
resolved to `MTR_3g077860` (`GCA_000219495.2`, *Medicago truncatula*,
66,807 bases) and `Os01g0106700` (`GCA_001433935.1`, rice, 35,487
bases). These are stranded genomic intervals including introns.

### C4 · Assembly representation in a whole-genome alignment

Script [hal.sh](hal.sh). Source [central HAL repository](https://ftp.ensembl.org/pub/misc/compara/multi/hal_files/).

```bash
./hal.sh summary "$v/assemblies.tsv" > "$v/add-c4.tsv"
```

Passed. The verified barley assembly metadata contains 77 distinct HAL
genome IDs, 77 distinct versioned assembly accessions, and zero rows
without an accession.
