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
| M2 | List sequenced green plant genomes or FTP annotations | GraphQL or FTP manifest, NCBI taxonomy | [taxonomy.py](taxonomy.py) | Python, requests, public NCBI taxdump | `./taxonomy.py taxdump.tar.gz --release 2.0` |
| F1 | List assembly and annotation files | FTP manifest | [ftp.sh](ftp.sh) | Bash, curl, jq | `./ftp.sh F1 GCA_030347555.1 species.json` |
| F2 | Download and verify selected files | FTP manifest and directory checksums | [ftp.sh](ftp.sh) | Bash, curl, jq, MD5 utility | `./ftp.sh F2 GCA_030347555.1 community_lablab_gsc 2025_05 downloads species.json genes.gff3.bgz` |
| G1 | Retrieve gene coordinates and transcript IDs | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py G1 --gene gene22190` |
| G2 | Retrieve external references | GraphQL | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py G2 --gene gene22190` |
| R1 | Retrieve the genomic sequence of a gene | GraphQL and refget | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py R1 > gene22190.fa` |
| R2 | Retrieve cDNA, CDS and protein sequences | GraphQL and refget | [ensembl.py](ensembl.py) | Python, requests | `./ensembl.py R2 > gene22190-products.fa` |
| C1 | Filter Homology Annotation predictions by query gene | FTP manifest and compressed TSV | [ftp.sh](ftp.sh) | Bash, curl, jq, gzip, MD5 utility | `./ftp.sh C1 GCA_030347555.1 community_lablab_gsc 2025_05 gene22190 species.json` |
| C2 | Inspect a whole-genome alignment and translate coordinates | Central HAL repository and local HAL | [hal.sh](hal.sh) | Bash, curl, halStats, halLiftover | `./hal.sh metadata barley` |

Download and reuse the manifest for repeated queries. Keep the manifest timestamp
and save a copy of the taxonomy dump if you need to reproduce the same catalogue.

```bash
curl -fL --retry 2 https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json -o species.json
curl -fL --retry 2 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz -o taxdump.tar.gz
python3 -m pip install requests
```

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
