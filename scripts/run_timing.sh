#!/usr/bin/env bash
# Measure run time and peak memory for seed 1 at every depth, one task at a time.
#
# Usage: scripts/run_timing.sh RUN_DIR [REPEATS] [DATA_DIR]
#   RUN_DIR   new directory; gets a copy of the committed code, the work directory and the trace
#   REPEATS   how often each caller runs on the same BAM file (default: 3)
#   DATA_DIR  directory filled by download_data.sh and extract_reads.sh (default: data)
#
# Leave the machine idle while this runs. Do not resume an interrupted run: start a new one.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -ge 1 ] || { sed -n '2,9p' "$0"; exit 2; }
[ ! -e "$1" ] || { echo "$1 already exists" >&2; exit 1; }
git -C "$root" diff --quiet HEAD || { echo "Commit your changes first" >&2; exit 1; }
data="$(cd "${3:-$root/data}" && pwd)"
mkdir -p "$1"
cd "$1"
git clone --quiet --no-hardlinks "$root" code
git -C code remote remove origin
echo "Code version: $(git -C code rev-parse HEAD)"

nextflow run code/timing.nf -c code/conf/timing.config -profile local \
    --fastq_1 "$data/fastq/HG002.chr20.300x.R1.fastq.gz" \
    --fastq_2 "$data/fastq/HG002.chr20.300x.R2.fastq.gz" \
    --fasta "$data/reference/GRCh38_no_alt.fa" \
    --bwa_index "$data/reference/bwa" \
    --region chr20 \
    --depths 5,10,15,20,30,50 \
    --source_depth 278 \
    --repeats "${2:-3}" \
    --outdir results
