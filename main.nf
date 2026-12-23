include { CHECK_READS          } from './modules/check_reads'
include { READS_TO_UBAM        } from './modules/reads_to_ubam'
include { SUBSAMPLE            } from './modules/subsample'
include { PREPARE_REFERENCE    } from './modules/prepare_reference'
include { RTG_FORMAT           } from './modules/rtg_format'
include { BWA_INDEX            } from './modules/bwa_index'
include { PREPARE_TRUTH        } from './modules/prepare_truth'
include { FASTQC               } from './modules/fastqc'
include { BWA_MEM              } from './modules/bwa_mem'
include { SORT_MARKDUP         } from './modules/sort_markdup'
include { MOSDEPTH             } from './modules/mosdepth'
include { GATK_HAPLOTYPECALLER } from './modules/gatk_haplotypecaller'
include { BCFTOOLS_CALL        } from './modules/bcftools_call'
include { FILTER_CALLS         } from './modules/filter_calls'
include { VCFEVAL              } from './modules/vcfeval'
include { SUMMARIZE_EVAL       } from './modules/summarize_eval'
include { MULTIQC              } from './modules/multiqc'

// Relative paths in the samplesheet are resolved from the pipeline directory.
def resolveFastq(String name, Integer line) {
    if (!name) {
        error "Samplesheet line ${line}: missing FASTQ path"
    }
    def isAbsolute = name.startsWith('/') || name.contains('://')
    return file(isAbsolute ? name : "${projectDir}/${name}", checkIfExists: true)
}

def readSamplesheet(String path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { line -> line.trim() }
    if (!lines || lines[0].trim() != 'sample,fastq_1,fastq_2') {
        error "Samplesheet must start with the header: sample,fastq_1,fastq_2"
    }
    if (lines.size() == 1) {
        error "Samplesheet has no samples: ${path}"
    }
    def rows = lines.drop(1).withIndex().collect { line, i ->
        def cells = line.split(',', -1).collect { cell -> cell.trim() }
        if (cells.size() != 3) {
            error "Samplesheet line ${i + 2}: expected 3 columns, found ${cells.size()}"
        }
        if (!(cells[0] ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
            error "Samplesheet line ${i + 2}: invalid sample name '${cells[0]}'"
        }
        if (cells[1] == cells[2]) {
            error "Samplesheet line ${i + 2}: fastq_1 and fastq_2 are the same file"
        }
        tuple([id: cells[0]], resolveFastq(cells[1], i + 2), resolveFastq(cells[2], i + 2))
    }
    def names = rows.collect { row -> row[0].id }
    if (names.toUnique().size() != names.size()) {
        error "Samplesheet has duplicate sample names"
    }
    return rows
}

def checkParams() {
    def missing = ['input', 'fasta', 'region', 'truth_vcf', 'truth_bed'].findAll { name -> !params[name] }
    if (missing) {
        error "Missing required parameters: ${missing.collect { name -> '--' + name }.join(', ')}"
    }
    if (!(params.arch in ['arm64', 'amd64'])) {
        error "--arch must be arm64 or amd64, not '${params.arch}'"
    }
    def unknown = params.callers.tokenize(',') - ['gatk', 'bcftools']
    if (unknown || !params.callers) {
        error "--callers accepts gatk and bcftools, separated by a comma. Got '${params.callers}'"
    }
}

// '5,10,20' -> [5, 10, 20]
def readNumbers(String name) {
    def cells = params[name].toString().tokenize(',').collect { cell -> cell.trim() }
    if (!cells || cells.any { cell -> !(cell ==~ /[1-9][0-9]*/) }) {
        error "--${name} must be positive whole numbers separated by commas, not '${params[name]}'"
    }
    return cells.collect { cell -> cell as Integer }.toUnique()
}

// One entry per depth and seed: [depth, seed, fraction of read pairs to keep]
def subsamplePlan() {
    if (!params.source_depth || !params.seeds) {
        error "--depths also needs --seeds and --source_depth"
    }
    def source = params.source_depth as BigDecimal
    return [readNumbers('depths'), readNumbers('seeds')].combinations().collect { depth, seed ->
        if (depth >= source) {
            error "--depths ${depth} is not below --source_depth ${source}"
        }
        tuple(depth, seed, String.format('%.6f', depth / source))
    }
}

workflow {
    main:
    checkParams()
    ch_reads = channel.fromList(readSamplesheet(params.input))
    fasta    = file(params.fasta, checkIfExists: true)

    // Inputs and reference
    CHECK_READS(ch_reads)
    if (params.depths) {
        READS_TO_UBAM(ch_reads)
        ch_subsamples = READS_TO_UBAM.out.bam
            .combine(channel.fromList(subsamplePlan()))
            .map { meta, ubam, depth, seed, fraction ->
                tuple([id: "${meta.id}_${depth}x_s${seed}".toString(), depth: depth, seed: seed], ubam, fraction)
            }
        SUBSAMPLE(ch_subsamples)
        ch_reads = SUBSAMPLE.out.reads
    }
    FASTQC(ch_reads)
    PREPARE_REFERENCE(fasta)
    RTG_FORMAT(fasta)
    ch_reference = PREPARE_REFERENCE.out.reference
    if (params.bwa_index) {
        ch_index = channel.value(file(params.bwa_index, type: 'dir', checkIfExists: true))
    }
    else {
        BWA_INDEX(fasta)
        ch_index = BWA_INDEX.out.index
    }
    PREPARE_TRUTH(
        file(params.truth_vcf, checkIfExists: true),
        file(params.truth_bed, checkIfExists: true),
        ch_reference,
        params.region,
    )

    // Reads to analysis-ready BAM
    BWA_MEM(ch_reads, fasta, ch_index)
    SORT_MARKDUP(BWA_MEM.out.bam, ch_reference)
    MOSDEPTH(SORT_MARKDUP.out.bam, params.region)

    // Variant calling
    def callers = params.callers.tokenize(',')
    ch_calls = channel.empty()
    if ('gatk' in callers) {
        GATK_HAPLOTYPECALLER(SORT_MARKDUP.out.bam, ch_reference, params.region)
        ch_calls = ch_calls.mix(
            GATK_HAPLOTYPECALLER.out.vcf.map { meta, vcf, tbi -> tuple(meta + [caller: 'gatk'], vcf, tbi) }
        )
    }
    if ('bcftools' in callers) {
        BCFTOOLS_CALL(SORT_MARKDUP.out.bam, ch_reference, params.region)
        ch_calls = ch_calls.mix(
            BCFTOOLS_CALL.out.vcf.map { meta, vcf, tbi -> tuple(meta + [caller: 'bcftools'], vcf, tbi) }
        )
    }

    ch_depth = MOSDEPTH.out.summary.map { meta, summary -> tuple(meta.id, summary) }
    ch_to_filter = ch_calls
        .map { meta, vcf, tbi -> tuple(meta.id, meta, vcf, tbi) }
        .combine(ch_depth, by: 0)
        .map { _id, meta, vcf, tbi, summary -> tuple(meta, vcf, tbi, summary) }
    FILTER_CALLS(ch_to_filter, params.region)

    // Comparison with the truth set, with and without the filters
    ch_eval = FILTER_CALLS.out.vcf
        .combine(channel.of('unfiltered', 'filtered'))
        .map { meta, vcf, tbi, set -> tuple(meta + [set: set], vcf, tbi) }
    VCFEVAL(ch_eval, PREPARE_TRUTH.out.truth, RTG_FORMAT.out.sdf, params.region)
    SUMMARIZE_EVAL(VCFEVAL.out.roc.map { _meta, dir -> dir }.collect())

    ch_qc = FASTQC.out.zip
        .mix(SORT_MARKDUP.out.stats, MOSDEPTH.out.files, SUMMARIZE_EVAL.out.tsv)
        .collect()
    MULTIQC(ch_qc)

    publish:
    bam     = SORT_MARKDUP.out.bam
    vcf     = FILTER_CALLS.out.vcf
    depth   = MOSDEPTH.out.files
    eval    = VCFEVAL.out.roc
    metrics = SUMMARIZE_EVAL.out.tsv
    multiqc = MULTIQC.out.html
}

output {
    bam     { path 'bam' }
    vcf     { path { meta, _vcf, _tbi -> "variants/${meta.caller}" } }
    depth   { path 'depth' }
    eval    { path 'vcfeval' }
    metrics { path '.' }
    multiqc { path '.' }
}
