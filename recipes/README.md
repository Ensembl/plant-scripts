# Accessing and Analysing Plant Genomic Data in Ensembl

These recipes accompany the Methods in Molecular Biology chapter on the unified
Ensembl platform. Run the examples from this directory. The earlier chapter,
*Scripting Analyses of Genomes in Ensembl Plants*, has its own
[historical recipes](ensembl-legacy/).

Use Python 3.10+ with `requests` for GraphQL and refget. File discovery and
downloads use Bash, curl and jq 1.6+, with gzip for homology data and either GNU
`md5sum` or macOS `md5` for verification. Coordinate translation also requires
the [HAL command-line tools](https://github.com/ComparativeGenomicsToolkit/hal).

| Recipe | Description | Access mechanism | Script | Dependencies | Example |
| --- | --- | --- | --- | --- | --- |
| M1 | Find genomes by assembly accession or scientific name | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py M1 --assembly GCA_030347555.1` |
| M2 | List green plant genomes in an integrated release | GraphQL and NCBI taxonomy | [taxonomy.py](taxonomy.py) | Python, requests, public NCBI taxdump | `./taxonomy.py taxdump.tar.gz --release 2.0` |
| M2 | List downloadable green plant annotations | FTP manifest and NCBI taxonomy | [taxonomy.py](taxonomy.py) | Python, requests, public NCBI taxdump | `./taxonomy.py taxdump.tar.gz --manifest species.json` |
| F1 | List assembly and annotation files | FTP manifest | [ftp.sh](ftp.sh) | Bash, curl, jq | `./ftp.sh F1 GCA_030347555.1 species.json` |
| F2 | Download and verify selected files | FTP manifest and directory checksums | [ftp.sh](ftp.sh) | Bash, curl, jq, MD5 utility | `./ftp.sh F2 GCA_030347555.1 community_lablab_gsc 2025_05 downloads species.json genes.gff3.bgz` |
| G1 | Retrieve gene coordinates and transcript IDs | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py G1 --gene gene22190` |
| G2 | Retrieve external references for wheat VRN-A1 | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py G2 --genome b97ecd27-6fc3-47de-8816-c63a4429bda9 --gene TraesCS5A03G0935400` |
| R1 | Retrieve the genomic sequence of a gene | GraphQL and refget | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py R1 > gene22190.fa` |
| R2 | Retrieve cDNA, CDS and protein sequences | GraphQL and refget | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py R2 > gene22190-products.fa` |
| C1 | Filter Homology Annotation predictions by query gene | FTP manifest and compressed TSV | [ftp.sh](ftp.sh) | Bash, curl, jq, gzip, MD5 utility | `./ftp.sh C1 GCA_030347555.1 ensembl 2025_10 ENSHZHG00000026604 species.json` |
| C2 | Translate a Nipponbare SD1 exon to Azucena | Central HAL repository metadata and local rice HAL | [hal.sh](hal.sh) | Bash, curl, halStats, halLiftover | `./hal.sh metadata rice rice`, then use the [rice lift-over commands](MANUSCRIPT.md#c2-translate-a-rice-exon-between-cultivars-with-hal) |

Download and reuse `species.json`, the public Ensembl FTP manifest. Keep the
manifest timestamp and save a copy of the taxonomy dump if you need to reproduce the same catalogue.

```bash
curl -fL --retry 2 https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json -o species.json
curl -fL --retry 2 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o taxdump.tar.gz
python3 -m pip install requests
```

M2 covers two catalogue scopes. GraphQL provides UUIDs for the requested
integrated release. The FTP manifest provides the downloadable annotation
catalogue, updated on its own schedule. Integrated release 2.0 predates the
latest partial releases. Use the lightweight GraphQL query with bounded
retries or filter a [saved response](MANUSCRIPT.md#m2-retrieve-genomes-belonging-to-a-taxonomic-group)
if the service returns intermittent HTTP 500 errors.

An Ensembl genome UUID identifies a versioned assembly and its annotation. The
hyacinth bean assembly `GCA_030347555.1` has a community annotation
(`06c079ae-950f-4ff3-9d7c-9ee447a85471`) and an alternative Ensembl annotation
(`f2913a6c-baed-4481-81c1-3763d39590c4`). For website links, use the assembly
accession for its designated reference annotation and the genome UUID to link
directly to an alternative. Use UUIDs to scope GraphQL gene queries.

Partial releases bring new genomes and annotations into Ensembl. Integrated
releases synchronize datasets and provide additional analyses. Dataset versions
and FTP annotation dates describe their respective sources. For example, the
alternative Lablab genebuild is `ENS01` in GraphQL and `ensembl/2025_10` on FTP.
Keep the provider and date with any downloaded file.

See the [manuscript snippets](MANUSCRIPT.md) for worked examples and the
[validation report](VALIDATION.md) for live results and caveats. Run the offline
tests with `python3 -m unittest -v`.

## Additional recipes

These examples use the same public services and identifiers. The
[validation report](VALIDATION.md#additional-recipes) records their inputs and
observed outputs.

| Recipe | Description | Access mechanism | Script | Dependencies | Example |
| --- | --- | --- | --- | --- | --- |
| M3 | Group assemblies and alternative annotations for a species | GraphQL or FTP manifest | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py M3 --species 'Lablab purpureus'` |
| F3 | Download selected files for multiple assemblies or cultivars | FTP manifest and directory checksums | [ftp.sh](ftp.sh) | Bash, curl, jq, MD5 utility | `./ftp.sh F3 selections.tsv downloads species.json` |
| F4 | Discover available variation files | FTP manifest | [ftp.sh](ftp.sh) | Bash, curl, jq | `./ftp.sh F4 GCA_001433935.1 species.json` |
| G3 | Retrieve gene structures and genomic exon coordinates | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py G3` |
| G4 | Retrieve protein family and domain matches plus available GO terms | GraphQL and FTP xref TSV | [ensembl.py](ensembl.py) | Python, requests | See example below |
| R3 | Retrieve upstream and downstream flanks | GraphQL and refget | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py R3 --bases 100` |
| C3 | Retrieve genomic FASTA for selected homologous genes from C1 | FTP homology TSV, GraphQL and refget | [homologs.py](homologs.py) | Python, requests, and C1 dependencies | See example below |
| C4 | Summarise genomes and assemblies in HAL metadata | Central HAL assembly TSV | [hal.sh](hal.sh) | Bash, curl to retrieve metadata | `./hal.sh summary barley/Barley-77-way_20260614.full.assemblies.tsv` |

M3 groups the genomes returned by the current GraphQL catalogue under their
assembly accession. Add `--manifest species.json` to group the downloadable
FTP annotations instead. Both routes accept a scientific name or exact
`--taxon`. Because catalogue coverage can vary, check the relevant source
when a cultivar or annotation is absent.

For F3, enter one four-column TSV row per assembly, provider, annotation date
and filename. Use F1 to select the records. The downloader places each file
under its assembly, provider and date to keep identical basenames distinct.

```bash
printf '%s\t%s\t%s\t%s\n' \
  GCA_030347555.1 community_lablab_gsc 2025_05 chromosomes.tsv.gz \
  GCA_949782835.1 community_ipk 2024_05 chromosomes.tsv.gz > selections.tsv
./ftp.sh F3 selections.tsv downloads species.json
```

G3 reports exon index within each transcript and one-based inclusive genomic
coordinates. R3 reports flanks in transcriptional orientation and clips them
at the assembly-region boundaries. The coordinates in the FASTA headers are
one-based inclusive.

G4 complements the general cross-reference query in G2. Retrieve the xref
file for the same genome annotation as the GraphQL query. The selected TSV rows report GO accession, description, and evidence
or assignment source where Ensembl supplies it. GraphQL returns the matched
family or domain source and amino-acid coordinates.

```bash
./ftp.sh F2 GCA_018294505.1 community_iwgsc 2018_04 downloads/wheat species.json xref.tsv.gz
./ensembl.py G4 --genome b97ecd27-6fc3-47de-8816-c63a4429bda9 \
  --gene TraesCS5A03G0935400 --xref downloads/wheat/xref.tsv.gz
```

For C3, generate a C1 result for the alternative Lablab annotation. Select
the desired reference assembly names from the `ref_assembly` column. The example
uses *Medicago truncatula* and *Oryza sativa* (Japonica Group). When
GraphQL returns several genome annotations for the same name, inspect the
matches and use G1 and R1 with the chosen UUID.

```bash
./ftp.sh C1 GCA_030347555.1 ensembl 2025_10 ENSHZHG00000026604 species.json > lablab-homology.tsv
./homologs.py lablab-homology.tsv MedtrA17_4.0 IRGSP-1.0 > homologs.fa
```

For C4, retrieve the metadata with `./hal.sh metadata barley` first. The
summary counts distinct HAL genome keys and distinct assembly accessions, and
reports entries without an accession. The barley metadata example only
requires the small public sidecars. The principal C2 example translates
a real Nipponbare exon to Azucena with the local rice HAL.
