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

## M2 · Viridiplantae — integrated release and FTP passed

Script [taxonomy.py](taxonomy.py). Sources [Ensembl GraphQL](https://www.ensembl.org/data/graphql),
[species.json](https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json) and
[NCBI taxonomy dump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz).

```bash
./taxonomy.py "$v/taxdump.tar.gz" --release 2.0 > "$v/revision/m2-live.tsv" 2> "$v/revision/m2-live.log"
./taxonomy.py "$v/taxdump.tar.gz" --graphql-json "$v/release.json" > "$v/final-review/m2-graph.tsv"
./taxonomy.py "$v/taxdump.tar.gz" --manifest "$v/species.json" > "$v/final-review/m2.tsv"
```

| Source | Green plant records | Distinct assembly accessions | Distinct taxonomy IDs |
| --- | ---: | ---: | ---: |
| Integrated GraphQL release 2.0 | 549 genome UUIDs | 548 | 384 |
| FTP manifest dated 2026-12-09 | 628 downloadable annotation rows | 615 | 422 |

The live release 2.0 request with only `genome_id`, `assembly_accession`,
`scientific_name`, `taxon_id`, and `release_number` returned 8,173 total
records on its first attempt. The green plant results matched the earlier
saved response. Earlier broad requests sometimes returned HTTP 500,
including some lightweight requests. The recipe now retries a read-only
release query at most twice (2 and 4 seconds apart) on timeout, connection
failure, or HTTP 500, 502, 503, or 504. Each request has a 60-second timeout.
GraphQL application errors are reported immediately. The bounded retry policy
was tested offline. The successful live call did not need it.

The exact GraphQL `species_taxonomy_id` search matched Lablab taxon 35936
and returned `GENOME_NOT_FOUND` for 33090. Both catalogue examples therefore
filter locally using NCBI parent links and merged-ID aliases. The integrated
release predates more recent partial releases, and the FTP manifest tracks
downloadable records on its own schedule. The FTP provides provider and date
but no UUIDs. Historical release 41 counts require its original snapshot.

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

## G2 · Chinese Spring wheat VRN-A1 external references — passed

Script [ensembl.py](ensembl.py). Source [Ensembl GraphQL](https://www.ensembl.org/data/graphql).

```bash
./ensembl.py M1 --assembly GCA_018294505.1 > "$v/revision/wheat.json"
./ensembl.py G2 --genome b97ecd27-6fc3-47de-8816-c63a4429bda9 --gene TraesCS5A03G0935400 > "$v/revision/vrn-a1-xref.json"
```

The Chinese Spring reference assembly IWGSC RefSeq v2.1 is
`GCA_018294505.1`. The live GraphQL lookup returned genome UUID
`b97ecd27-6fc3-47de-8816-c63a4429bda9`. The FTP manifest places its
annotation under `community_iwgsc/2018_04`. Here the FTP date is a directory
identifier. The live GraphQL genome record returned `is_reference=false`
and did not provide a genebuild dataset entry, so assembly identity and
annotation provenance were checked separately. [IWGSC reference assembly publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC8360199/)

The VRN-A1 RefSeq v2.1 gene `TraesCS5A03G0935400` controls
vernalization response. Its transcripts end in `.1` and `.2`, and the
corresponding product IDs end in `.1.CDS` and `.2.CDS`. At gene and
transcript level the xref lists were empty. Representative product xrefs:

| Product suffix | Database | Accession | Description returned |
| --- | --- | --- | --- |
| `.1.CDS` | UniProtKB/TrEMBL | `Q5ETV1` | MADS-box protein |
| `.1.CDS` | UniParc | `UPI00004CC909` | No description |
| `.2.CDS` | UniProtKB/TrEMBL | `A0A3B6KM19` | Truncated transcription factor CAULIFLOWER A-like |

The legacy VRN-A1 ID `TraesCS5A02G391700` returned `GENE_NOT_FOUND` in
this genome. VRN-B1 (`TraesCS5B03G0986000`) and Rht-B1
(`TraesCS4B03G0093100`) both returned product xrefs, domain matches and GO
terms in the same genome. VRN-A1 was selected because it illustrates
vernalization with informative matches across all three annotation types.
[WheatOmics VRN-A1](https://wheatomics.sdau.edu.cn/genes/detail.html?id=17)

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

## C2 · Rice HAL coordinate translation — passed

Script [hal.sh](hal.sh). Sources [central Ensembl HAL repository](https://ftp.ensembl.org/pub/misc/compara/multi/hal_files/),
[Ensembl GraphQL](https://www.ensembl.org/data/graphql) and [Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/).

The public metadata for `Rice_27-way_202208.hal` lists Ensembl as the
source, release date 2022-08, and file size 9,256,259,371 bytes. The
downloaded assembly and alignment TSVs and SHA-512 sidecar matched the
copies supplied alongside the local file. `shasum -a 512 -c` verified the
local alignment. HAL 2.2 from Cactus 3.3.0 reported 53 genomes including
26 reconstructed ancestors. The public TSV lists 27 input assemblies.

| Cultivar | HAL genome name | Public assembly metadata | Ensembl assembly | Sequence `1` length |
| --- | --- | --- | --- | ---: |
| Nipponbare | `oryza_sativa.IRGSP-1.0` | `GCF_001433935.1` | `GCA_001433935.1` | 43,270,923 |
| Azucena | `oryza_sativa_azucena.AzucenaRS1` | `GCA_009830595.1` | `GCA_009830595.1` | 44,011,168 |

The RefSeq and GenBank accessions are the paired IRGSP-1.0 records.
The HAL metadata explicitly lists six extra sequences for Nipponbare.
For the tested chromosome, streaming sequence `1` through `hal2fasta
--sequence 1` and computing the MD5 of the uppercase bases yielded the
GraphQL region checksum on both assemblies (`db9bc24dfc44fdfa8a1e603465a35ca2`
for Nipponbare and `320652372f61158fb7ae050184dc3b1a` for Azucena).
[NCBI BioProject](https://www.ncbi.nlm.nih.gov/bioproject/245403) and
[Ensembl Nipponbare assembly](https://www.ensembl.org/genome/GCA_001433935.1).

```bash
./hal.sh metadata "$v/revision/rice-metadata" rice > "$v/revision/rice-metadata.txt"
hal=../../rice_hal_files/Rice_27-way_202208.hal
source=oryza_sativa.IRGSP-1.0
target=oryza_sativa_azucena.AzucenaRS1
halStats "$hal" --genomes > "$v/revision/hal-genomes.txt"
halStats "$hal" --chromSizes "$source" > "$v/revision/source-sizes.tsv"
halStats "$hal" --chromSizes "$target" > "$v/revision/azucena-sizes.tsv"
./ensembl.py G3 --genome 3edf686b-9125-455c-9192-f3c42db1a5c4 --gene Os01g0883800 > "$v/revision/sd1.json"
printf '1\t38383124\t38383446\tSD1_exon2\t0\t+\n' > "$v/revision/sd1-exon.bed"
./hal.sh lift "$hal" "$source" "$v/revision/sd1-exon.bed" "$target" "$v/revision/azucena-exon.bed"
```

The selected feature is exon 2 of SD1 transcript `Os01t0883800-02`
(`Os01t0883800-02-E2`), sequence `1`, plus strand, GraphQL coordinates
`38383125–38383446` (one-based inclusive). The semidwarfing gene encodes
gibberellin 20-oxidase 2, an established rice plant-height locus.
[RiceWiki SD1 record](https://ngdc.cncb.ac.cn/ricewiki/index.php/Sd1).

Input BED:

```text
1	38383124	38383446	SD1_exon2	0	+
```

Output BED, one contiguous 322 bp mapping:

```text
1	39051855	39052177	SD1_exon2	0	+
```

The annotation comparison used these commands:

```bash
./ftp.sh F2 GCA_009830595.1 community_gramene 2020_12 "$v/revision/azucena" "$v/species.json" genes.gff3.bgz
./ensembl.py G1 --genome 1db4f0d9-9648-4501-a554-3c02a2059288 --gene OsAzu_01g0042700
gzip -dc "$v/revision/azucena/genes.gff3.bgz" |
  awk -F '\t' '$1 == "1" && $3 == "exon" && $4 <= 39052177 && $5 >= 39051856'
```

The full gene input `1:38382384–38385469` in BED coordinates produced two
target blocks, `1:39051115–39052467` and `1:39052468–39054201`, both
positive strand. This is why the manuscript uses one exon. The
checksum-verified Azucena `community_gramene/2020_12` GFF3 places exon 2
`OsAzu_01g0042700.01.exon2` and a CDS feature at the exact mapped coordinates
`39051856–39052177` (one-based inclusive). Public GraphQL also returned gene
`OsAzu_01g0042700`, transcript `OsAzu_01g0042700.01`, and gene bounds
`39051110–39054236`. This positional concordance alone does not establish
gene orthology.

### Barley metadata and synthetic test

The independent barley example `./hal.sh metadata "$v/final-review/barley" barley`
retrieved the 77-way assembly TSV, alignment TSV and checksum sidecar.
The metadata describes a Minigraph-Cactus alignment dated 2026-06-14,
131,456,900,854 bytes. The full barley file was not downloaded and its
coordinate translation remains untested. A separate tiny synthetic test
mapped `chrA:2–6` to `chrB:5–9` with HAL 2.2, as expected.

## Offline checks

```bash
python3 -m unittest -v
ruff check ensembl.py taxonomy.py homologs.py test_recipes.py
ruff format --check --line-length 110 ensembl.py taxonomy.py homologs.py test_recipes.py
bash -n ftp.sh
bash -n hal.sh
```

The final review passed all twelve offline tests, Ruff lint and formatting,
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

### G4 · Chinese Spring VRN-A1 protein matches and GO terms — passed

Scripts [ensembl.py](ensembl.py) and [ftp.sh](ftp.sh). Sources
[Ensembl GraphQL](https://www.ensembl.org/data/graphql) and
[Ensembl FTP](https://ftp.ebi.ac.uk/pub/ensemblorganisms/).

```bash
./ftp.sh F2 GCA_018294505.1 community_iwgsc 2018_04 "$v/revision/wheat" "$v/species.json" xref.tsv.gz
./ensembl.py G4 --genome b97ecd27-6fc3-47de-8816-c63a4429bda9 --gene TraesCS5A03G0935400 --xref "$v/revision/wheat/xref.tsv.gz" > "$v/revision/TraesCS5A03G0935400-g4.json"
```

GraphQL returned Pfam `PF00319` (SRF-TF), `PF01486` (K-box), and
PANTHER `PTHR48019` (SERUM RESPONSE FACTOR HOMOLOG) for both VRN-A1 products.
For product `TraesCS5A03G0935400.1.CDS`, the respective amino-acid
intervals were 10–57, 83–172, and 3–182.
The 13 MiB checksum-verified TSV yielded 19 GO xref rows across the two
transcript products. For the first product, `GO:0000977` describes RNA
polymerase II transcription regulatory region sequence-specific DNA binding
and cites `InterPro:IPR033896:IEA` and `UniProtKB/TrEMBL:Q5ETV1:IEA`.
It also returned `GO:0005634` (nucleus) and `GO:0046983` (protein
dimerization activity). The xref evidence strings are provided by Ensembl.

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
