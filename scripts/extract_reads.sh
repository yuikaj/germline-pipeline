#!/usr/bin/env bash
# Convert the downloaded chr20 BAM back to paired FASTQ files.
#
# Usage: scripts/extract_reads.sh [BAM] [OUT_PREFIX] [THREADS]
#
# The BAM holds only reads that an earlier aligner (novoalign) placed on chr20.
# Pairs with one read on another chromosome are incomplete here. Those single
# reads are written to a separate file and counted, and are not used further.
# Reads from chr20 that were placed elsewhere are missing and cannot be counted.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
bam="${1:-data/reads/HG002.GRCh38.300x_chr20.bam}"
prefix="${2:-data/fastq/HG002.chr20.300x}"
threads="${3:-8}"

[ -s "$bam" ] || { echo "ERROR: $bam is missing or empty" >&2; exit 1; }
case "$(uname -m)" in arm64|aarch64) arch=arm64 ;; *) arch=amd64 ;; esac
image="$(awk -F'\t' -v a="$arch" '$1=="bwa_samtools" && $2==a {sub(/:[^:]*$/, "", $3); print $3 "@" $4}' resources/containers.tsv)"
mkdir -p "$(dirname "$prefix")"

docker run --rm -v "$root:/w" -w /w "$image" bash -euo pipefail -c '
    bam=$1; out=$2; t=$3
    samtools quickcheck -v "$bam"
    samtools collate -u -O -@ "$t" -T "$out.collate" "$bam" \
        | samtools fastq -n -F 0x900 -@ "$t" -0 "$out.other.fastq.gz" -s "$out.singletons.fastq.gz" \
              -1 "$out.R1.fastq.gz" -2 "$out.R2.fastq.gz" -
    count() { echo $(( $(bgzip -@ "$t" -dc "$1" | wc -l) / 4 )); }
    r1=$(count "$out.R1.fastq.gz"); r2=$(count "$out.R2.fastq.gz")
    [ "$r1" = "$r2" ] || { echo "ERROR: R1 has $r1 reads but R2 has $r2" >&2; exit 1; }
    printf "metric\tvalue\npairs\t%s\nsingle_reads_mate_elsewhere\t%s\nother_reads\t%s\n" \
        "$r1" "$(count "$out.singletons.fastq.gz")" "$(count "$out.other.fastq.gz")" > "$out.counts.tsv"
' _ "$bam" "$prefix" "$threads"
cat "$prefix.counts.tsv"
