#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail

base=https://ftp.ensembl.org/pub/misc/compara/multi/hal_files
prefix=Barley-77-way_20260614.full

case ${1:-} in
    metadata)
        out=${2:-.}
        case ${3:-barley} in
            barley) ;;
            rice) prefix=Rice_27-way_202208 ;;
            *) echo "Choose barley or rice for metadata" >&2; exit 2 ;;
        esac
        mkdir -p -- "$out"
        tmp=$(mktemp -d "$out/.hal-metadata.XXXXXXXX")
        trap 'rm -rf -- "$tmp"' EXIT
        for suffix in assemblies.tsv alignment.tsv hal.sha512sum; do
            file=$prefix.$suffix
            curl -fsSL --retry 2 --connect-timeout 20 --max-time 60 "$base/$file" -o "$tmp/$file"
        done
        for file in "$tmp/"*; do
            mv -f -- "$file" "$out/"
        done
        head -n 6 "$out/$prefix.assemblies.tsv"
        cat "$out/$prefix.alignment.tsv"
        printf '\n'
        ;;
    summary)
        assemblies=${2:-$prefix.assemblies.tsv}
        awk -F '\t' '
            NR == 1 {
                for (i = 1; i <= NF; i++) {
                    if ($i == "hal_genome") genome = i
                    if ($i == "accession") assembly = i
                }
                next
            }
            genome && $genome != "" {
                names[$genome] = 1
                if (assembly && $assembly != "") accessions[$assembly] = 1
                else missing++
            }
            END {
                if (!genome || !assembly) {
                    print "Expected hal_genome and accession columns" > "/dev/stderr"
                    exit 1
                }
                for (name in names) genome_count++
                for (accession in accessions) assembly_count++
                printf "HAL genome IDs\t%d\nVersioned assembly accessions\t%d\nRows without accession\t%d\n",
                    genome_count, assembly_count, missing
            }
        ' "$assemblies"
        ;;
    lift)
        if [[ $# != 6 ]]; then
            echo "Usage: $0 lift ALIGNMENT.hal SOURCE INPUT.bed TARGET OUTPUT.bed" >&2
            exit 2
        fi
        hal=$2 source=$3 input=$4 target=$5 output=$6
        genomes=$(halStats "$hal" --genomes)
        printf '%s\n' "$genomes" >&2
        for genome in "$source" "$target"; do
            if ! printf '%s\n' "$genomes" | tr ' ' '\n' | grep -Fx "$genome" >/dev/null; then
                echo "Genome $genome is not present in $hal" >&2
                exit 1
            fi
        done
        tmp=$(mktemp "${output}.part.XXXXXXXX")
        trap 'rm -f -- "$tmp"' EXIT
        halLiftover "$hal" "$source" "$input" "$target" "$tmp"
        mv -f -- "$tmp" "$output"
        if [[ ! -s $output ]]; then
            echo "No mapped intervals" >&2
        fi
        ;;
    *)
        echo "Usage: $0 metadata [OUTDIR [barley|rice]] | summary [ASSEMBLIES.tsv] | lift ALIGNMENT.hal SOURCE INPUT.bed TARGET OUTPUT.bed" >&2
        exit 2
        ;;
esac
