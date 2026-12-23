process BWA_INDEX {
    tag "${fasta.name}"
    label 'bwa_samtools'

    input:
    path fasta

    output:
    path 'bwa', emit: index

    script:
    """
    mkdir bwa
    bwa index -p bwa/${fasta.name} ${fasta}
    """
}
