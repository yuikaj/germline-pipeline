process MOSDEPTH {
    tag "${meta.id}"
    label 'mosdepth'

    input:
    tuple val(meta), path(bam), path(bai)
    val region

    output:
    path "${meta.id}.mosdepth.*.txt", emit: summary

    script:
    def contig = region.replaceFirst(/:\d+-\d+$/, '')
    """
    mosdepth --no-per-base --threads ${task.cpus} --chrom '${contig}' ${meta.id} ${bam}
    """
}
