// Time measurement for the depth experiment: one task at a time, fixed CPUs per task.
// Accuracy is not measured here. Results are read from the Nextflow trace.
include { READS_TO_UBAM        } from './modules/reads_to_ubam'
include { SUBSAMPLE            } from './modules/subsample'
include { PREPARE_REFERENCE    } from './modules/prepare_reference'
include { BWA_MEM              } from './modules/bwa_mem'
include { SORT_MARKDUP         } from './modules/sort_markdup'
include { GATK_HAPLOTYPECALLER } from './modules/gatk_haplotypecaller'
include { BCFTOOLS_CALL        } from './modules/bcftools_call'

// Alignment runs once per depth. Each caller runs params.repeats times on the same BAM file.
workflow {
    main:
    fasta = file(params.fasta, checkIfExists: true)
    index = file(params.bwa_index, type: 'dir', checkIfExists: true)
    def depths = params.depths.toString().tokenize(',').collect { depth -> depth as Integer }
    def plan = depths.collect { depth ->
        tuple(depth, String.format('%.6f', depth / (params.source_depth as BigDecimal)))
    }

    READS_TO_UBAM(channel.of(
        tuple([id: 'HG002'], file(params.fastq_1, checkIfExists: true), file(params.fastq_2, checkIfExists: true))
    ))
    PREPARE_REFERENCE(fasta)
    SUBSAMPLE(
        READS_TO_UBAM.out.bam.combine(channel.fromList(plan)).map { _meta, ubam, depth, fraction ->
            tuple([id: "HG002_${depth}x_s${params.seed}".toString(), depth: depth, seed: params.seed], ubam, fraction)
        }
    )
    BWA_MEM(SUBSAMPLE.out.reads, fasta, index)
    SORT_MARKDUP(BWA_MEM.out.bam, PREPARE_REFERENCE.out.reference)

    ch_bam = SORT_MARKDUP.out.bam
        .combine(channel.of(1..(params.repeats as Integer)))
        .map { meta, bam, bai, n -> tuple(meta + [repeat: n], bam, bai) }
    GATK_HAPLOTYPECALLER(ch_bam, PREPARE_REFERENCE.out.reference, params.region)
    BCFTOOLS_CALL(ch_bam, PREPARE_REFERENCE.out.reference, params.region)
}
