// Store the read pairs in an unaligned BAM so that every subsample reads one file.
process READS_TO_UBAM {
    tag "${meta.id}"
    label 'bwa_samtools'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(meta), path("${meta.id}.unaligned.bam"), emit: bam

    script:
    """
    samtools import -@ ${task.cpus} -1 ${r1} -2 ${r2} -o ${meta.id}.unaligned.bam
    """
}
