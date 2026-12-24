#!/usr/bin/env bash
# Unpack the downloaded reference genome and build its bwa index (about an hour).
#
# Usage: scripts/prepare_reference.sh [DATA_DIR]
#   DATA_DIR  directory filled by download_data.sh (default: data)
#
# Finished files are kept. Each output gets its final name only when it is complete.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
reference="$(cd "${1:-$root/data}" && pwd)/reference"
fasta="$reference/GRCh38_no_alt.fa"
case "$(uname -m)" in arm64|aarch64) arch=arm64 ;; *) arch=amd64 ;; esac
image="$(awk -F'\t' -v a="$arch" '$1=="bwa_samtools" && $2==a {sub(/:[^:]*$/, "", $3); print $3 "@" $4}' \
    "$root/resources/containers.tsv")"

if [ ! -s "$fasta" ]; then
    gzip -dc "$reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz" > "$fasta.part"
    mv "$fasta.part" "$fasta"
fi
if [ ! -d "$reference/bwa" ]; then
    rm -rf "$reference/bwa.part"
    mkdir "$reference/bwa.part"
    docker run --rm -v "$reference:/reference" -w /reference "$image" \
        bwa index -p "bwa.part/${fasta##*/}" "${fasta##*/}"
    mv "$reference/bwa.part" "$reference/bwa"
fi
ls -l "$fasta" "$reference/bwa"
