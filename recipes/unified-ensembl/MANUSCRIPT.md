# Programming recipes for the manuscript

Run these examples from `recipes/unified-ensembl`. Python examples require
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

Download the public NCBI taxonomy and reuse the FTP manifest from F1. The
script walks parent IDs towards Viridiplantae (33090), following merged-ID
aliases where needed. The FTP output lists annotation provider and date for
each assembly.

```bash
curl -fL --retry 2 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o taxdump.tar.gz
./taxonomy.py taxdump.tar.gz --manifest species.json > viridiplantae-ftp-annotations.tsv
./taxonomy.py taxdump.tar.gz --release 2.0 --assembly GCA_030347555.1
```

The scoped GraphQL command provides genome UUIDs and available genebuild
metadata for the selected assembly. A GraphQL `species_taxonomy_id` search takes
a single taxon ID and yielded no genome for the kingdom itself. A release-wide
GraphQL request can supply genome UUIDs for one release. If the service times
out, use the manifest catalogue and scoped queries or process a previously
saved successful GraphQL response.

```bash
# Optional release-wide UUID catalogue. Use a release exposed by GraphQL.
./taxonomy.py taxdump.tar.gz --release 2.0 > viridiplantae-genomes.tsv
# Alternatively save a lightweight release query and process its response.
curl -fLSs --max-time 60 https://www.ensembl.org/data/graphql \
  -H 'Content-Type: application/json' \
  --data '{"query":"{genomes(by_keyword:{release_version:2.0}){genome_id assembly_accession scientific_name taxon_id release_number is_reference}}"}' \
  -o release.json
./taxonomy.py taxdump.tar.gz --graphql-json release.json > viridiplantae-genomes.tsv
```

The two outputs describe different public datasets. Preserve the GraphQL release,
FTP manifest and NCBI taxonomy snapshots alongside the results. These sources
provide current catalogues. Historical release 41 counts require its original
release snapshot.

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
path selected in F1. Run the following from the directory with the local copy.

```bash
base=https://ftp.ebi.ac.uk/pub/ensemblorganisms
path=GCA/030/347/555/1/community_lablab_gsc/2025_05/geneset/genes.gff3.bgz
file=${path##*/}
curl -fL "$base/${path%/*}/md5sum.txt" -o md5sum.txt
awk -v file="$file" '$2 == file { print; found++ } END { if (found != 1) exit 1 }' \
  md5sum.txt > selected.md5 &&
md5sum --check selected.md5
```

On macOS substitute `md5 -r "$file" | awk '{print $1}'` to compute the digest,
then compare it with the first field of `selected.md5`. The script uses GNU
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

Select the `homology_data` path for the required annotation from F1. The command
verifies the gzip-compressed TSV against its directory's checksum and prints
the header and rows matching `query_gene_stable_id`.

```bash
./ftp.sh C1 GCA_030347555.1 community_lablab_gsc 2025_05 gene22190 species.json
```

These predictions come from BLAST best-hit comparisons with reference
collections. `homolog_rbbh` labels reciprocal best hits and `homolog_bbh`
labels best hits. Hierarchical Orthologous Groups are planned separately for
Integrated Release 3 via the Compara API and Ensembl website.

Use `ref_assembly` to search GraphQL by exact assembly name. Check the expected
organism and assembly before using the result's UUID with the
`ref_gene_stable_id`. If the lookup returns several genome annotations, inspect
the candidates and verify that the intended stable ID resolves. For example,
`Dasnov3.0` returned the nine-banded armadillo genome
`5c7c9d78-9568-4a62-b716-bcd782b3f852` and the TSV gene
`ENSDNOG00000032601` resolved there.

```python
from ensembl import find_genomes, gene_sequence, get_gene, print_fasta

for genome in find_genomes(assembly_name="Dasnov3.0"):
    print(genome["scientific_name"], genome["assembly_accession"], genome["genome_id"])
target = get_gene("5c7c9d78-9568-4a62-b716-bcd782b3f852", "ENSDNOG00000032601")
print_fasta(target["stable_id"], gene_sequence(target))
```

## C2. Access whole-genome alignments and translate coordinates

```bash
./hal.sh metadata barley
awk -F '\t' '$1 ~ /_(barke|bowman)$/' barley/Barley-77-way_20260614.full.assemblies.tsv
```

The `hal_genome` column gives the genome keys used in HAL and the `accession`
column links each key to an assembly. For example, `hordeum_vulgare_barke` maps
to `GCA_949782835.1` and `hordeum_vulgare_bowman` to `GCA_949783105.1`. The
separate alignment TSV records the method and file size.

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
Barke chromosome inventory were checked. The barley HAL is about 122 GiB and its
lift-over was unexecuted. The [validation report](VALIDATION.md) includes a
small, tested HAL example.
