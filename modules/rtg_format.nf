process RTG_FORMAT {
    tag "${fasta.name}"
    label 'rtg'

    input:
    path fasta

    output:
    path 'sdf', emit: sdf

    script:
    """
    rtg format -o sdf ${fasta}
    """
}
