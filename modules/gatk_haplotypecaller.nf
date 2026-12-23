// Call SNPs and indels of one sample with GATK HaplotypeCaller.
//
// Inputs
//   meta              map; meta.id is the sample name
//   bam, bai          coordinate-sorted, duplicate-marked BAM and its index
//   fasta, fai, dict  reference with both of its index files
//   region            contig or contig:start-end to call
// Output
//   <sample>.gatk.vcf.gz and .tbi: unfiltered calls, sample column named meta.id
process GATK_HAPLOTYPECALLER {
    tag "${meta.id}"
    label 'gatk4'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    val region

    output:
    tuple val(meta), path("${meta.id}.gatk.vcf.gz"), path("${meta.id}.gatk.vcf.gz.tbi"), emit: vcf

    script:
    error "GATK_HAPLOTYPECALLER is not implemented yet: see modules/gatk_haplotypecaller.nf"
}
