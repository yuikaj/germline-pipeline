// Keep a random fraction of read pairs. samtools decides from a hash of the read name and
// the seed, so mates stay together and the same seed always gives the same reads. With one
// seed, the reads of a lower depth are a subset of the reads of a higher depth.
//
// Reads that were already subsampled with the same seed would all pass the hash test again.
// The count check stops the run when the kept fraction is not the requested one.
process SUBSAMPLE {
    tag "${meta.id}"
    label 'bwa_samtools'

    input:
    tuple val(meta), path(ubam), val(fraction)

    output:
    tuple val(meta), path("${meta.id}_R1.fastq.gz"), path("${meta.id}_R2.fastq.gz"), emit: reads

    script:
    """
    samtools view -u --subsample ${fraction} --subsample-seed ${meta.seed} --save-counts counts.json ${ubam} \\
        | samtools fastq -@ ${task.cpus} -n -1 ${meta.id}_R1.fastq.gz -2 ${meta.id}_R2.fastq.gz -s /dev/null -0 /dev/null -

    count() { grep -oE "\\"\$1\\" *: *[0-9]+" counts.json | grep -oE '[0-9]+\$'; }
    awk -v total="\$(count records_processed)" -v kept="\$(count records_filter_accepted)" -v f=${fraction} 'BEGIN {
        pairs = total / 2; expected = pairs * f; limit = 6 * sqrt(pairs * f * (1 - f)) + 1
        diff = kept / 2 - expected; if (diff < 0) diff = -diff
        if (total == 0 || diff > limit) {
            printf "ERROR: ${meta.id}: kept %d of %d read pairs, expected about %d. Were the input reads already subsampled with seed ${meta.seed}?\\n", kept / 2, pairs, expected > "/dev/stderr"
            exit 1
        }
    }'
    """
}
