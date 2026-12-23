#!/usr/bin/env bash
# Cross-check: compare the 30x, seed 1 calls with the v5.0q truth set using hap.py.
#
# Usage: scripts/run_happy.sh RUN_DIR [DATA_DIR]
#   RUN_DIR   directory of a finished run_experiment.sh run. Output goes to RUN_DIR/happy.
#
# The truth records are the ones the pipeline used: chr20, without records that have a FILTER value.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -ge 1 ] || { sed -n '2,8p' "$0"; exit 2; }
run="$(cd "$1" && pwd)"
data="$(cd "${2:-$root/data}" && pwd)"
truth="$data/truth/v5.0q/HG002_GRCh38_v5.0q_smvar"
mkdir -p "$run/happy"

image() { awk -F'\t' -v tool="$1" '$1 == tool && $2 == "amd64" { sub(/:[^:]*$/, "", $3); print $3 "@" $4 }' \
    "$root/resources/containers.tsv"; }
in_container() {
    local name="$1"; shift
    docker run --rm --platform linux/amd64 -v "$run:/run_dir" -v "$data:/data:ro" "$(image "$name")" "$@"
}

in_container bcftools bcftools view -f .,PASS -t chr20 "/data/${truth#"$data"/}.vcf.gz" \
    -Oz -o /run_dir/happy/truth.vcf.gz -W=tbi
for caller in gatk bcftools; do
    in_container hap.py /opt/hap.py/bin/hap.py /run_dir/happy/truth.vcf.gz \
        "/run_dir/results/variants/$caller/HG002_30x_s1.$caller.filtered.vcf.gz" \
        -f "/data/${truth#"$data"/}.benchmark.bed" -r /data/reference/GRCh38_no_alt.fa -l chr20 \
        -o "/run_dir/happy/$caller" --engine=vcfeval --threads 4 > "$run/happy/$caller.log" 2>&1
done
