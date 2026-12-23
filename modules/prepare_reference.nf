process PREPARE_REFERENCE {
    tag "${fasta.name}"
    label 'bwa_samtools'

    input:
    path fasta

    output:
    tuple path(fasta, includeInputs: true), path("${fasta.name}.fai"), path("${fasta.baseName}.dict"), emit: reference

    script:
    """
    samtools faidx ${fasta}
    samtools dict ${fasta} -o ${fasta.baseName}.dict
    """
}
