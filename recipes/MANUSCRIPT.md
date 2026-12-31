# Programming recipes for the manuscript

Run these examples from `recipes`. Python examples require
Python 3.10+ and `requests` and import helpers from the accompanying scripts.
See the [validation report](VALIDATION.md) for observed outputs.

## M1. Identify genomes associated with an assembly

Submit GraphQL requests to `https://www.ensembl.org/data/graphql`, checking both
HTTP status and the JSON `errors` field. The reusable `fetch_data` helper does
both. Pass values as query variables.

```python
from ensembl import fetch_data

query = """
query ($search: GenomeBySpecificKeywordInput!) {
  genomes(by_keyword: $search) {
    genome_id assembly_accession scientific_name release_number
    dataset { dataset_type name version release_type }
  }
}
"""
search = {"assembly_accession_id": "GCA_030347555.1"}
# To search by species, use {"scientific_name": "Lablab purpureus"}.
for genome in fetch_data(query, {"search": search})["genomes"] or []:
    genebuilds = [d for d in genome["dataset"] or [] if d["dataset_type"] == "genebuild"]
    print(genome["genome_id"], genome["assembly_accession"], genebuilds)
```

The two UUIDs scope gene queries to different annotations of the same assembly.
Use `06c079ae-950f-4ff3-9d7c-9ee447a85471` for the community annotation and
`f2913a6c-baed-4481-81c1-3763d39590c4` for the Ensembl annotation. On the
website the assembly accession is a shortcut for its designated annotation.
Use a genome UUID to link to a specific alternative annotation.

## M2. Retrieve genomes belonging to a taxonomic group

Join the public Ensembl FTP manifest (`species.json`) to the NCBI taxonomy.
The script follows parent links towards Viridiplantae (NCBI taxonomy ID
33090), resolving merged IDs where needed. The resulting TSV lists
assemblies and their annotation providers and dates.

```bash
curl -fL --retry 2 https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json -o species.json
curl -fL --retry 2 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o taxdump.tar.gz
./taxonomy.py taxdump.tar.gz --manifest species.json > viridiplantae-ftp-annotations.tsv
```

The FTP manifest contains no genome UUIDs. For a named assembly, use M1 or
the scoped GraphQL command below to resolve UUIDs and genebuild versions.
As an optional UUID catalogue for one release, fetch a lightweight GraphQL
response and apply the same NCBI lineage filter.

```bash
./taxonomy.py taxdump.tar.gz --release 2.0 --assembly GCA_030347555.1
# Optional release-wide query.
./taxonomy.py taxdump.tar.gz --release 2.0 > viridiplantae-genomes.tsv
```

To save a lightweight response, run
`{ genomes(by_keyword: { release_version: 2.0 }) { genome_id assembly_accession scientific_name taxon_id release_number } }`
in the GraphQL playground or submit it to the endpoint with `fetch_data`
from M1 and save its result wrapped in a JSON `data` object. Run
`./taxonomy.py taxdump.tar.gz --graphql-json release.json > viridiplantae-genomes.tsv`
with the saved response. Repeat
release-wide API requests returned HTTP 500. The successful saved release 2.0
response yielded 549 green plant genome UUIDs (548 assemblies), while the
FTP join yielded 628 annotation rows (615 assemblies). Keep the source
snapshots alongside the results. Historical partial release 41 counts require
the original snapshot.

## F1. Discover bulk files on the Ensembl FTP site

Download `species.json` once. The jq expression prints provider, annotation
date, file category, basename and relative path. Dashes mark entries under the
manifest's assembly-level file groups. Those paths can still resolve under a
provider and date directory.

```bash
base=https://ftp.ebi.ac.uk/pub/ensemblorganisms
curl -fL --retry 2 "$base/species.json" -o species.json
jq -r --arg acc GCA_030347555.1 '
  .species[] | .assemblies[$acc] // empty
  | paths(type == "string") as $p
  | select(any($p[]; . == "files"))
  | (if $p[0] == "genebuild_providers" then [$p[1], $p[2]] else ["-", "-"] end)
    as [$provider, $date]
  | [$provider, $date, $p[-2], $p[-1], getpath($p)] | @tsv
' species.json
```

The equivalent command with a header is
`./ftp.sh F1 GCA_030347555.1 species.json`.

## F2. Download sequences and annotations

Select the filenames reported by F1. The script downloads the manifest-selected
files into a temporary location beside each destination, verifies them using
the directory's `md5sum.txt`, and then publishes the verified files.

```bash
./ftp.sh F2 GCA_030347555.1 community_lablab_gsc 2025_05 downloads species.json \
  unmasked.fa.bgz genes.gff3.bgz
```

For a smaller check, substitute `chromosomes.tsv.gz` for the genomic FASTA. To
retrieve a different annotation product, select its listed name, such as
`cdna.fa.bgz`. To check a downloaded file manually on Linux, use the manifest
path selected in F1. The example checks the copy under `downloads/`.

```bash
(
  set -e
  cd downloads
  base=https://ftp.ebi.ac.uk/pub/ensemblorganisms
  path=GCA/030/347/555/1/community_lablab_gsc/2025_05/geneset/genes.gff3.bgz
  file=${path##*/}
  curl -fL "$base/${path%/*}/md5sum.txt" -o md5sum.txt
  awk -v file="$file" '$2 == file { print; found++ } END { if (found != 1) exit 1 }' \
    md5sum.txt > selected.md5
  md5sum --check selected.md5
)
```

On macOS replace the final command with
`test "$(md5 -q "$file")" = "$(awk '{print $1}' selected.md5)"`. The script uses GNU
`md5sum` when present and macOS `md5` otherwise.

## G1. Retrieve a gene and its transcripts

Scope the query using the community genome UUID and stable gene ID. The
location belongs to the assembly region named in `slice.region`.

```python
from ensembl import COMMUNITY, get_gene

gene = get_gene(COMMUNITY, "gene22190", """
  stable_id symbol
  slice {
    region { name sequence { checksum } }
    location { start end }
    strand { value }
  }
  transcripts { stable_id }
""")
print(gene)
```

## G2. Retrieve external references

```python
from ensembl import COMMUNITY, REFERENCES, get_gene

print(get_gene(COMMUNITY, "gene22190", REFERENCES))
```

`REFERENCES` selects `external_references { accession_id name source { name } }`
at gene and transcript level and under `transcripts.product_generating_contexts.product`.
The example returned empty lists at all three levels. Genomes with xrefs
can provide accessions and source database names at any of these levels.

### G4. Complement cross-references with protein matches and GO terms

For the alternative Lablab annotation, GraphQL returned PANTHER family
`PTHR37079` and Pfam domain `PF00454` for products of
`ENSHZHG00000026604`. The matching FTP cross-reference table also returned
GO annotations including `GO:0004674` (protein serine/threonine kinase activity).

```bash
./ftp.sh F2 GCA_030347555.1 ensembl 2025_10 downloads species.json xref.tsv.gz
./ensembl.py G4 --genome f2913a6c-baed-4481-81c1-3763d39590c4 \
  --gene ENSHZHG00000026604 --xref downloads/xref.tsv.gz
```

## R1. Retrieve the genomic sequence of a gene

GraphQL reports one-based inclusive coordinates. Refget takes a zero-based
start and exclusive end. Send `start - 1` and `end`, then check the returned
length against `end - start + 1`.

```python
from ensembl import COMMUNITY, fetch_sequence, get_gene, print_fasta

gene = get_gene(COMMUNITY, "gene22190")
region_slice = gene["slice"]
start, end = (region_slice["location"][key] for key in ("start", "end"))
checksum = region_slice["region"]["sequence"]["checksum"]
sequence = fetch_sequence(checksum, {"start": start - 1, "end": end})
if len(sequence) != end - start + 1:
    raise ValueError("Unexpected refget sequence length")
if region_slice["strand"]["value"] == -1:
    complement = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
    sequence = sequence.translate(complement)[::-1]
print_fasta(gene["stable_id"], sequence)
```

The executable example `./ensembl.py R1` outputs the gene in transcriptional
orientation. Add `--genomic-orientation` for the region's orientation.

## R2. Retrieve complete transcript and protein sequences

In GraphQL, request `cdna { sequence { checksum } }`,
`cds { sequence { checksum } }`, and `product { stable_id type sequence { checksum } }`
under each transcript's `product_generating_contexts`. Fetch each available
sequence with `https://www.ensembl.org/data/refget/sequence/{checksum}` and no
interval parameters. The helper checks the product type and skips absent
sequences, including missing CDS or protein products.

```python
from ensembl import COMMUNITY, PRODUCTS, get_gene, print_fasta, transcript_sequences

gene = get_gene(COMMUNITY, "gene22190", PRODUCTS)
for identifier, sequence in transcript_sequences(gene, COMMUNITY):
    print_fasta(identifier, sequence)
```

## C1. Retrieve Homology Annotation predictions

Select the `homology_data` path for the alternative Ensembl annotation of
`GCA_030347555.1` from F1. The script verifies the compressed TSV against
its directory checksum and selects rows by `query_gene_stable_id`.

```bash
./ftp.sh C1 GCA_030347555.1 ensembl 2025_10 ENSHZHG00000026604 species.json > lablab-homology.tsv
awk -F '\t' 'NR == 1 || $2 == "MedtrA17_4.0" || $2 == "IRGSP-1.0"' lablab-homology.tsv
```

The `homolog_bbh` label denotes a BLAST best hit. The `homolog_rbbh` label
denotes a reciprocal BLAST best hit. The *Medicago truncatula* and *Oryza
sativa* (Japonica Group) examples returned `homolog_rbbh` rows. Planned
Hierarchical Orthologous Groups will be available separately via the Compara
API and Ensembl website.

Use `ref_assembly` to search GraphQL by exact assembly name and
`ref_gene_stable_id` to locate the gene in the returned genome. The
verified plant examples were:

| Reference assembly name | Assembly accession | Target gene stable ID |
| --- | --- | --- |
| `MedtrA17_4.0` | `GCA_000219495.2` | `MTR_3g077860` |
| `IRGSP-1.0` | `GCA_001433935.1` | `Os01g0106700` |

### C3. Retrieve the selected plant homologues as FASTA

```bash
./homologs.py lablab-homology.tsv MedtrA17_4.0 IRGSP-1.0 > lablab-homologues.fa
```

The helper resolves each reference assembly through GraphQL and retrieves
the stranded genomic interval with the same functions as G1 and R1. If an
assembly name resolves to multiple Ensembl annotations, inspect the genomes
and choose the UUID explicitly for G1 and R1.

## C2. Access whole-genome alignments and translate coordinates

### Validated barley metadata retrieval

```bash
./hal.sh metadata barley
awk -F '\t' '$1 ~ /_(barke|bowman)$/' barley/Barley-77-way_20260614.full.assemblies.tsv
```

The `hal_genome` column gives the genome keys used in HAL and the `accession`
column links each key to an assembly. For example, `hordeum_vulgare_barke` maps
to `GCA_949782835.1` and `hordeum_vulgare_bowman` to `GCA_949783105.1`. The
separate alignment TSV records the method and file size.

### Barley coordinate translation (unexecuted)

After obtaining the HAL file and verifying its SHA-512 checksum
(`sha512sum -c` on Linux, `shasum -a 512 -c` on macOS), use the HAL sequence
names in the BED. The example targets a 10 kb window on Barke assembly sequence
`OX459902.1`. Check the assembly sequence name against the HAL sequence list
before using it.

```bash
hal=barley/Barley-77-way_20260614.full.hal
source=hordeum_vulgare_barke
target=hordeum_vulgare_bowman
halStats "$hal" --genomes
halStats "$hal" --chromSizes "$source"
# Set chrom to the sequence name corresponding to OX459902.1 in the HAL.
chrom=OX459902.1
printf '%s\t1000000\t1010000\tbarke_window\n' "$chrom" > barke.bed
halLiftover "$hal" "$source" barke.bed "$target" bowman.bed
```

BED uses zero-based, half-open intervals. Inspect the output for split,
multiple or absent mappings. The barley assembly metadata and the underlying
Barke chromosome inventory were checked. The barley HAL is about 122 GiB.
Its internal sequence name and coordinate translation remain unverified. The
[validated synthetic lift-over](VALIDATION.md#validated-synthetic-coordinate-translation)
used a tiny HAL with a known three-base offset.
