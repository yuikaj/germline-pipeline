#!/usr/bin/env bash
# Sensitivity analysis: repeat every comparison of a finished run with vcfeval --ref-overlap.
#
# Usage: scripts/rerun_ref_overlap.sh RUN_DIR RESULTS_NAME [PATTERN]
#   RESULTS_NAME  results or results_v4.2.1; output goes to RUN_DIR/RESULTS_NAME.ref_overlap
#   PATTERN       only comparisons whose name matches, for example 'HG002_30x_s1.*' (default: all)
#
# By default vcfeval rejects calls whose REF alleles overlap, even if the shared bases do not
# change. bcftools writes indels in repeats with the whole repeat in REF, so a correct call
# next to such an indel can be counted as an error. --ref-overlap allows this.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
[ $# -ge 2 ] || { sed -n '2,11p' "$0"; exit 2; }
run="$(cd "$1" && pwd)"
results="$2"
out="$results.ref_overlap"
trace="$run/$results/pipeline_info/trace.tsv"

work_dir() {
    local hash; hash="$(awk -F'\t' -v p="$1" '$3 == p { print $2 }' "$trace" | tail -1)"
    (cd "$run" && ls -d work/"$hash"*)
}
image() { awk -F'\t' -v arch="$(uname -m | sed 's/x86_64/amd64/')" -v tool="$1" \
    '$1 == tool && $2 == arch { sub(/:[^:]*$/, "", $3); print $3 "@" $4 }' "$root/resources/containers.tsv"; }
truth="$(work_dir PREPARE_TRUTH)"
sdf="$(work_dir RTG_FORMAT)/sdf"
mkdir -p "$run/$out/vcfeval"

compare() {
    local name="$1" sample caller set records=()
    set="${name##*.}"; caller="${name%.*}"; caller="${caller##*.}"; sample="${name%%.*}"
    [ "$set" = unfiltered ] && records=(--all-records)
    [ -e "$run/$out/vcfeval/$name/done" ] && return
    rm -rf "${run:?}/$out/vcfeval/$name"
    docker run --rm -v "$run:/r" -w /r -e RTG_MEM=4G "$rtg" rtg vcfeval \
        --baseline "$truth/truth.vcf.gz" --evaluation-regions "$truth/truth.bed" --template "$sdf" \
        --calls "results/variants/$caller/$sample.$caller.filtered.vcf.gz" --region chr20 \
        --vcf-score-field QUAL --output-mode annotate --threads 2 --ref-overlap ${records[@]+"${records[@]}"} \
        --output "$out/vcfeval/$name" > "$run/$out/$name.log" 2>&1
}
export -f compare
export run out truth sdf rtg
rtg="$(image rtg)"
(cd "$run/$results/vcfeval" && ls -d ${3:-*}) | xargs -P 3 -I{} bash -euo pipefail -c 'compare {}'
"$root/bin/summarize_vcfeval.py" "$run/$out"/vcfeval/* > "$run/$out/metrics_mqc.tsv"
