// Haplotype-aware comparison. meta.set is "unfiltered" (every call) or "filtered" (calls that
// pass the filter rules). QUAL ranks the calls because every caller writes it.
process VCFEVAL {
    tag "${meta.id}.${meta.caller}.${meta.set}"
    label 'rtg'

    input:
    tuple val(meta), path(calls), path(calls_tbi)
    tuple path(truth), path(truth_tbi), path(bed)
    path sdf
    val region

    output:
    tuple val(meta), path("${meta.id}.${meta.caller}.${meta.set}"), emit: roc

    script:
    def records = meta.set == 'unfiltered' ? '--all-records' : ''
    def heap = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    """
    sample=\$(gzip -cd ${calls} | awk -F'\\t' '\$1 == "#CHROM" { for (i = 10; i <= NF; i++) print \$i; exit }' || true)
    [ "\$sample" = '${meta.id}' ] || {
        echo "ERROR: ${calls.name}: expected sample ${meta.id}, found '\$sample'" >&2; exit 1; }
    export RTG_MEM=${heap}G
    rtg vcfeval --baseline ${truth} --calls ${calls} --template ${sdf} \\
        --evaluation-regions ${bed} --region '${region}' \\
        --vcf-score-field QUAL --output-mode annotate --threads ${task.cpus} ${records} \\
        --output ${meta.id}.${meta.caller}.${meta.set}
    """
}
