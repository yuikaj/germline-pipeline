#!/usr/bin/env bash
# Build the small test data set in tests/data from the full input data.
#
# Usage: scripts/make_test_data.sh [BAM] [BAI]
#
# A 200 kb window of chr20 becomes a stand-alone reference contig named
# "chr20_mini". Truth variants and BED files are shifted to its coordinates.
# About one tenth of the 300x read pairs are kept (roughly 30x). Pairs with one
# read outside the window are dropped, so depth falls off at both ends.
# This data is for testing the pipeline only. It says nothing about accuracy.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
bam="${1:-data/reads/HG002.GRCh38.300x_chr20.bam}"
bai="${2:-$bam.bai}"
start=6200000   # 0-based
end=6400000
contig=chr20_mini
seed_fraction=1.1   # samtools view -s: seed 1, keep 10% of read names
out=tests/data

case "$(uname -m)" in arm64|aarch64) arch=arm64 ;; *) arch=amd64 ;; esac
image() { awk -F'\t' -v t="$1" -v a="$arch" '$1==t && $2==a {sub(/:[^:]*$/, "", $3); print $3 "@" $4}' resources/containers.tsv; }
run()   { local img; img="$(image "$1")"; shift; docker run --rm -i -v "$root:/w" -w /w "$img" "$@"; }

mkdir -p "$out"

# Reference window
run bwa_samtools samtools faidx data/reference/GRCh38_no_alt.fa "chr20:$((start + 1))-$end" \
    | sed "1s/.*/>$contig/" > "$out/reference.fa"

# Reads: primary pairs with both reads placed in the window, in name order
run bwa_samtools bash -euo pipefail -c '
    samtools view -u -F 0x900 -s "$1" -X "$2" "$3" "$4" \
        | samtools sort -n -u -T /tmp/sort - \
        | samtools fastq -n -s /dev/null -0 /dev/null -1 "$5/reads_R1.fastq.gz" -2 "$5/reads_R2.fastq.gz" -
' _ "$seed_fraction" "$bam" "$bai" "chr20:$((start + 1))-$end" "$out"

# Truth variants that lie fully inside the window
{
    echo "##fileformat=VCFv4.2"
    echo "##contig=<ID=$contig,length=$((end - start))>"
    echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n'
    run bcftools bcftools view -H -r "chr20:$((start + 1))-$end" \
        data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz
} | awk -v OFS='\t' -v s="$start" -v e="$end" -v c="$contig" '
    /^#/ { print; next }
    $2 > s && $2 + length($4) - 1 <= e {
        split($10, gt, ":"); print c, $2 - s, ".", $4, $5, ".", "PASS", ".", "GT", gt[1]
    }' > "$out/truth.vcf"

shift_bed() { # stdin: chr20 BED, stdout: clipped and shifted BED
    awk -v OFS='\t' -v s="$start" -v e="$end" -v c="$contig" '
        $1 == "chr20" && $3 > s && $2 < e {
            a = ($2 < s ? s : $2) - s; b = ($3 > e ? e : $3) - s; print c, a, b
        }'
}
shift_bed < data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed > "$out/truth.bed"
for name in AllTandemRepeatsandHomopolymers_slop5 lowmappabilityall alldifficultregions; do
    gunzip -c "data/stratifications/v3.6/GRCh38_$name.bed.gz" | shift_bed > "$out/$name.bed"
done

(cd "$out" && for f in reference.fa reads_R1.fastq.gz reads_R2.fastq.gz truth.vcf truth.bed *slop5.bed low*.bed all*.bed; do
    if command -v sha256sum >/dev/null; then sha256sum "$f"; else shasum -a 256 "$f"; fi
done | sort -k2 -u) > "$out/SHA256SUMS"
