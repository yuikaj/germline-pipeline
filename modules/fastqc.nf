process FASTQC {
    tag "${meta.id}"
    label 'fastqc'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    path '*_fastqc.zip', emit: zip

    script:
    """
    ln -s ${r1} ${meta.id}_R1.fastq.gz
    ln -s ${r2} ${meta.id}_R2.fastq.gz
    fastqc --threads ${task.cpus} --dir . ${meta.id}_R1.fastq.gz ${meta.id}_R2.fastq.gz
    """
}
