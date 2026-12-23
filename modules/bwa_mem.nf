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
    // bwa expands the literal \t in the read group. LB is the sample name because the
    // input files do not say which library a read came from.
    def readGroup = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tLB:${meta.id}\\tPL:ILLUMINA"
    // -K fixes the batch size, so the result does not depend on the number of threads.
    """
    bwa mem -t ${task.cpus} -K 100000000 -R '${readGroup}' ${index}/${fasta.name} ${r1} ${r2} \\
        | samtools view -b -o ${meta.id}.unsorted.bam -
    """
}
