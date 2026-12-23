#!/usr/bin/env bash
# Run the depth experiment described in docs/preregistration.md.
#
# Usage: scripts/run_experiment.sh RUN_DIR [DATA_DIR]
#   RUN_DIR   new or existing directory outside the repository's tracked files. It gets a copy
#             of the committed code, the work directory and the results.
#   DATA_DIR  directory filled by download_data.sh and extract_reads.sh (default: data)
#
# The run uses its own copy of the code, so later edits cannot change a run in progress.
# Run the same command again to continue after an interruption.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -ge 1 ] || { sed -n '2,12p' "$0"; exit 2; }
mkdir -p "$1"
run="$(cd "$1" && pwd)"
data="$(cd "${2:-$root/data}" && pwd)"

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
    --truth_vcf "$data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz" \
    --truth_bed "$data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed" \
    --callers gatk,bcftools \
    --depths 5,10,15,20,30,50 \
    --seeds 1,2,3,4,5 \
    --source_depth 278 \
    --outdir results
