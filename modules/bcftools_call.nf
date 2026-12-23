// Call SNPs and indels of one sample with bcftools mpileup and the multiallelic caller.
// Output: unfiltered calls. mpileup keeps its default limit of 250 reads per position.
process BCFTOOLS_CALL {
    tag "${meta.id}"
    label 'bcftools'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    val region

    output:
    tuple val(meta), path("${meta.id}.bcftools.vcf.gz"), path("${meta.id}.bcftools.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools mpileup -Ou -f ${fasta} -r '${region}' -a FORMAT/AD,FORMAT/DP ${bam} \\
        | bcftools call -m -v -Oz -o ${meta.id}.bcftools.vcf.gz -W=tbi
    """
}
