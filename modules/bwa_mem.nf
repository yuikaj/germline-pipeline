// Align one sample's read pairs to the whole reference.
//
// Inputs
//   meta    map; meta.id is the sample name
//   r1, r2  gzipped FASTQ files with the same read names in the same order
//   fasta   reference FASTA; only its name is needed, to find the index files
//   index   directory with <fasta name>.amb, .ann, .bwt, .pac and .sa
// Output
//   <sample>.unsorted.bam, in the order bwa writes it (both mates together)
// SORT_MARKDUP stops with an error unless
//   - the header has an @RG line and every @RG has SM equal to meta.id
//   - the @SQ lines match the reference
process BWA_MEM {
    tag "${meta.id}"
    label 'bwa_samtools'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')
    path fasta
    path index

    output:
    tuple val(meta), path("${meta.id}.unsorted.bam"), emit: bam

    script:
    error "BWA_MEM is not implemented yet: see modules/bwa_mem.nf"
}
