#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail

base=https://ftp.ebi.ac.uk/pub/ensemblorganisms
mode=${1:-}
if [[ $mode != F1 && $mode != F2 && $mode != F3 && $mode != F4 && $mode != C1 ]]; then
    echo "Usage: $0 F1 [ASSEMBLY [MANIFEST]]" >&2
    echo "       $0 F2 [ASSEMBLY [PROVIDER [DATE [OUTDIR [MANIFEST [FILENAME...]]]]]]" >&2
    echo "       $0 F3 SELECTIONS.tsv [OUTDIR [MANIFEST]]" >&2
    echo "       $0 F4 [ASSEMBLY [MANIFEST]]" >&2
    echo "       $0 C1 [ASSEMBLY [PROVIDER [DATE [GENE [MANIFEST]]]]]" >&2
    exit 2
fi
if [[ $mode == F4 ]]; then
    assembly=${2:-GCA_001433935.1}
else
    assembly=${2:-GCA_030347555.1}
fi
provider=${3:-community_lablab_gsc}
annotation_date=${4:-2025_05}
if [[ $mode == F1 || $mode == F4 ]]; then
    manifest=${3:-}
elif [[ $mode == F3 ]]; then
    manifest=${4:-}
else
    manifest=${6:-}
fi

tmp=$(mktemp -d)
partial=
trap 'if [[ -n $partial ]]; then rm -f -- "$partial"; fi; rm -rf -- "$tmp"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
download() {
    curl --fail --location --silent --show-error --retry 2 --retry-connrefused --connect-timeout 20 \
        --speed-limit 1024 --speed-time 60 --output "$2" "$1"
}
if [[ -z $manifest ]]; then
    manifest=$tmp/species.json
    download "$base/species.json" "$manifest"
fi

if [[ $mode == F3 ]]; then
    selections=${2:?Supply a tab-separated selection file}
    out=${3:-downloads}
    while IFS= read -r row || [[ -n $row ]]; do
        if [[ -z $row || $row == \#* ]]; then
            continue
        fi
        IFS=$'\t' read -r accession provider date filename extra <<< "$row"
        if [[ ! $accession =~ ^GC[AF]_[0-9]+\.[0-9]+$ || ! $provider =~ ^[[:alnum:]_][[:alnum:]_.-]*$ ||
              ! $date =~ ^[0-9]{4}_[0-9]{2}$ || -z $filename || -n $extra ]]; then
            echo "Expected assembly, provider, annotation date and file basename: $row" >&2
            exit 1
        fi
        bash "$0" F2 "$accession" "$provider" "$date" "$out/$accession/$provider/$date" "$manifest" "$filename"
    done < "$selections"
    exit
fi

jq -r --arg acc "$assembly" '
  .species[] | .assemblies[$acc] // empty
  | paths(type == "string") as $p
  | select(any($p[]; . == "files"))
  | (if $p[0] == "genebuild_providers" then [$p[1], $p[2]] else ["-", "-"] end)
    as [$provider, $date]
  | [$provider, $date, $p[-2], $p[-1], getpath($p)] | @tsv
' "$manifest" | LC_ALL=C sort -u > "$tmp/files.tsv"
if [[ ! -s $tmp/files.tsv ]]; then
    echo "No manifest files for $assembly" >&2
    exit 1
fi
if [[ $mode == F4 ]]; then
    printf 'provider\tannotation_date\tcategory\tfilename\tpath\n'
    awk -F '\t' '$3 == "variation_data"' "$tmp/files.tsv"
    exit
fi
if [[ $mode == F1 ]]; then
    printf 'provider\tannotation_date\tcategory\tfilename\tpath\n'
    cat "$tmp/files.tsv"
    exit
fi
awk -F '\t' -v p="$provider" -v d="$annotation_date" '$1 == p && $2 == d' \
    "$tmp/files.tsv" > "$tmp/annotation.tsv"
if [[ ! -s $tmp/annotation.tsv ]]; then
    echo "No files for $assembly / $provider / $annotation_date" >&2
    exit 1
fi

download_verified() {
    local path=$1 destination=$2 name expected
    name=${path##*/}
    download "$base/${path%/*}/md5sum.txt" "$tmp/md5sum.txt"
    expected=$(awk -v name="$name" '
        $2 == name || $2 == "*" name { print $1; count++ }
        END { if (count != 1) exit 1 }
    ' "$tmp/md5sum.txt") || {
        echo "Expected exactly one Ensembl MD5 for $path" >&2
        return 1
    }
    if [[ ! $expected =~ ^[[:xdigit:]]{32}$ ]]; then
        echo "Invalid MD5 for $path" >&2
        return 1
    fi
    # A temporary file beside the destination lets mv publish the verified data atomically.
    partial=$(mktemp "${destination}.part.XXXXXXXX")
    download "$base/$path" "$partial"
    if command -v md5sum >/dev/null; then
        printf '%s  %s\n' "$expected" "$partial" | md5sum --check --status
    else
        [[ $(md5 -q "$partial") == "$expected" ]]
    fi || {
        echo "MD5 mismatch for $path" >&2
        return 1
    }
    mv -f -- "$partial" "$destination"
    partial=
}

if [[ $mode == C1 ]]; then
    gene=${5:-gene22190}
    path=$(awk -F '\t' '$3 == "homology_data" && $4 == "homology.tsv.gz" { print $5 }' \
        "$tmp/annotation.tsv")
    if [[ -z $path || $path == *$'\n'* ]]; then
        echo "Expected one homology.tsv.gz for $assembly / $provider / $annotation_date" >&2
        exit 1
    fi
    download_verified "$path" "$tmp/homology.tsv.gz"
    gzip -dc "$tmp/homology.tsv.gz" | awk -F '\t' -v gene="$gene" '
        NR == 1 {
            for (i = 1; i <= NF; i++) if ($i == "query_gene_stable_id") column = i
            if (column) print
            next
        }
        column && $column == gene { print }
        END {
            if (!column) {
                print "Missing query_gene_stable_id header" > "/dev/stderr"
                exit 1
            }
        }
    '
    exit
fi

out=${5:-.}
shift "$(( $# < 6 ? $# : 6 ))"
if [[ $# == 0 ]]; then
    set -- unmasked.fa.bgz genes.gff3.bgz
fi
mkdir -p -- "$out"
for name in "$@"; do
    path=$(awk -F '\t' -v name="$name" '$1 == "-" && $4 == name { print $5 }' "$tmp/files.tsv")
    annotation_path=$(awk -F '\t' -v name="$name" '$4 == name { print $5 }' "$tmp/annotation.tsv")
    if [[ -n $annotation_path ]]; then
        path=$annotation_path
    fi
    if [[ -z $path || $path == *$'\n'* ]]; then
        echo "Expected one manifest path for $name" >&2
        exit 1
    fi
    download_verified "$path" "$out/${path##*/}"
    printf '%s\t%s\n' "$out/${path##*/}" "$base/$path"
done
