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

### Integrated release catalogue via GraphQL

Select an integrated release with `release_version`. Request only the fields
needed to identify genomes and filter them by taxonomy. The recipe walks
NCBI parent links, including merged IDs, to find descendants of Viridiplantae
(taxon 33090).

```graphql
query ($release: Float!) {
  genomes(by_keyword: {release_version: $release}) {
    genome_id assembly_accession scientific_name taxon_id release_number
  }
}
```

```bash
curl -fL --retry 2 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o taxdump.tar.gz
./taxonomy.py taxdump.tar.gz --release 2.0 > viridiplantae-genomes.tsv
```

The lightweight release 2.0 query returned 8,173 genome records, including
549 green plant genome UUIDs on 548 assemblies. The request has a 60-second
timeout and at most two retries for transient failures. Earlier release-wide
requests returned intermittent HTTP 500 errors. For a reproducible rerun,
save the response JSON from the GraphQL playground using
`{"release": 2.0}` as the variables, then run
`./taxonomy.py taxdump.tar.gz --graphql-json release.json`.

### Download catalogue via FTP

Use the same public NCBI taxonomy dump to filter the FTP manifest.
The TSV lists downloadable annotations by assembly, provider and date.

```bash
curl -fL --retry 2 https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json -o species.json
./taxonomy.py taxdump.tar.gz --manifest species.json > viridiplantae-ftp-annotations.tsv
```

The FTP snapshot yielded 628 annotation rows for 615 assemblies. Integrated
release 2.0 predates the latest partial releases, and the FTP catalogue
updates on its own schedule as datasets become available. The two results
describe different scopes and units. Preserve source snapshots with the
results. Historical partial release 41 counts require the original snapshot.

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

## G2. Retrieve external references for a bread wheat gene

VRN-A1 on chromosome 5A helps control the flowering response to prolonged
cold (vernalization). Use the Chinese Spring IWGSC RefSeq v2.1 assembly
`GCA_018294505.1`, genome UUID `b97ecd27-6fc3-47de-8816-c63a4429bda9`,
and gene `TraesCS5A03G0935400`. [WheatOmics VRN-A1 record](https://wheatomics.sdau.edu.cn/genes/detail.html?id=17)

```python
from ensembl import get_gene

wheat_uuid = "b97ecd27-6fc3-47de-8816-c63a4429bda9"
vrn_a1 = "TraesCS5A03G0935400"
xrefs = "external_references { accession_id name description source { name } }"
gene = get_gene(wheat_uuid, vrn_a1, f"""
  stable_id {xrefs}
  transcripts {{
    stable_id {xrefs}
    product_generating_contexts {{ product {{ stable_id {xrefs} }} }}
  }}
""")
print(gene)
```

The gene and transcripts returned empty external-reference lists. The
product `TraesCS5A03G0935400.1.CDS` returned UniProtKB/TrEMBL `Q5ETV1` and
UniParc `UPI00004CC909`, illustrating the importance of checking products.

### G4. Complement external references with protein matches and GO terms

Using the same wheat gene, query product `family_matches` with
`relative_location { start end }` and
`sequence_family { accession_id description source { name } }`. GraphQL
returned Pfam `PF00319` (SRF-TF MADS domain) and `PF01486` (K-box), plus
PANTHER family `PTHR48019`. For GO annotations, use the cross-reference TSV
for the same annotation, `community_iwgsc/2018_04`.

```bash
./ftp.sh F2 GCA_018294505.1 community_iwgsc 2018_04 downloads/wheat species.json xref.tsv.gz
./ensembl.py G4 --genome b97ecd27-6fc3-47de-8816-c63a4429bda9 \
  --gene TraesCS5A03G0935400 --xref downloads/wheat/xref.tsv.gz
```

For example, the TSV associates its first product with `GO:0000977`,
RNA polymerase II transcription regulatory region sequence-specific DNA
binding, with IEA evidence from InterPro and UniProtKB/TrEMBL.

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

## C2. Translate a rice exon between cultivars with HAL

Use the public assembly TSV to identify Nipponbare
(`oryza_sativa.IRGSP-1.0`, `GCF_001433935.1` in HAL metadata) and Azucena
(`oryza_sativa_azucena.AzucenaRS1`, `GCA_009830595.1`). The corresponding
Nipponbare assembly in Ensembl is `GCA_001433935.1`. Use the local 27-way
HAL file and inspect its actual genome and sequence names.

```bash
./hal.sh metadata rice rice
hal=../../rice_hal_files/Rice_27-way_202208.hal  # Set to your local copy.
source=oryza_sativa.IRGSP-1.0
target=oryza_sativa_azucena.AzucenaRS1
halStats "$hal" --genomes
halStats "$hal" --chromSizes "$source"
halStats "$hal" --chromSizes "$target"
```

Ensembl GraphQL gives exon 2 of the Nipponbare semidwarfing gene SD1
(`Os01g0883800`, transcript `Os01t0883800-02`) on sequence `1`,
bases `38383125–38383446` on the positive strand. Retrieve the exon coordinates
with G3 and subtract one from the inclusive start to make a BED interval.
The full gene aligned in two blocks, so use this exon to illustrate a contiguous
translation. [RAP-DB SD1 record](https://rapdb.dna.affrc.go.jp/locus/?name=Os01g0883800)

```bash
./ensembl.py G3 --genome 3edf686b-9125-455c-9192-f3c42db1a5c4 --gene Os01g0883800
printf '1\t38383124\t38383446\tSD1_exon2\t0\t+\n' > nipponbare.bed
halLiftover "$hal" "$source" nipponbare.bed "$target" azucena.bed
cat azucena.bed
```

The output was one 322 bp interval on Azucena sequence `1`,
`39051855–39052177` (zero-based, half-open), strand `+`. It exactly overlaps
exon 2 of Azucena transcript `OsAzu_01g0042700.01`. Coordinate translation
locates aligned sequence. Establishing gene orthology requires separate evidence.
For the unrelated barley alignment, the repository includes a metadata discovery
example without a full HAL download.
