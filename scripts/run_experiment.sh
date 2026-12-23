#!/usr/bin/env bash
# Run the depth experiment described in docs/preregistration.md.
#
# Usage: scripts/run_experiment.sh RUN_DIR [DATA_DIR] [TRUTH]
#   RUN_DIR   new or existing directory outside the repository's tracked files. It gets a copy
#             of the committed code, the work directory and the results.
#   DATA_DIR  directory filled by download_data.sh and extract_reads.sh (default: data)
#   TRUTH     GIAB truth set, v5.0q (default) or v4.2.1. A second truth set in the same RUN_DIR
#             reuses the finished alignments and calls, and only repeats the comparison.
#
# The run uses its own copy of the code, so later edits cannot change a run in progress.
# Run the same command again to continue after an interruption.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -ge 1 ] || { sed -n '2,14p' "$0"; exit 2; }
mkdir -p "$1"
run="$(cd "$1" && pwd)"
data="$(cd "${2:-$root/data}" && pwd)"

case "${3:-v5.0q}" in
    v5.0q)  truth="$data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar"
            truth_vcf="$truth.vcf.gz"; truth_bed="$truth.benchmark.bed"; outdir=results ;;
    v4.2.1) truth="$data/truth/v4.2.1/HG002_GRCh38_1_22_v4.2.1_benchmark"
            truth_vcf="$truth.vcf.gz"; truth_bed="${truth}_noinconsistent.bed"; outdir=results_v4.2.1 ;;
    *)      echo "Unknown truth set: $3" >&2; exit 2 ;;
esac

if [ ! -d "$run/code" ]; then
    git -C "$root" diff --quiet HEAD || { echo "Commit your changes first" >&2; exit 1; }
    git clone --quiet --no-hardlinks "$root" "$run/code"
    git -C "$run/code" remote remove origin
fi
echo "Code version: $(git -C "$run/code" rev-parse HEAD)"

printf 'sample,fastq_1,fastq_2\nHG002,%s,%s\n' \
    "$data/fastq/HG002.chr20.300x.R1.fastq.gz" "$data/fastq/HG002.chr20.300x.R2.fastq.gz" \
    > "$run/samplesheet.csv"

cd "$run"
nextflow run code/main.nf -profile local -resume \
    --input samplesheet.csv \
    --fasta "$data/reference/GRCh38_no_alt.fa" \
    --bwa_index "$data/reference/bwa" \
    --region chr20 \
    --truth_vcf "$truth_vcf" \
    --truth_bed "$truth_bed" \
    --callers gatk,bcftools \
    --depths 5,10,15,20,30,50 \
    --seeds 1,2,3,4,5 \
    --source_depth 278 \
    --outdir "$outdir"
