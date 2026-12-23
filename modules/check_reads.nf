// Fail on empty files and on R1/R2 files that do not hold the same read names in the
// same order. bwa mem only warns when one file is shorter, which would lose reads silently.
process CHECK_READS {
    tag "${meta.id}"
    label 'bwa_samtools'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(meta), path("${meta.id}.pairs.txt"), emit: pairs

    script:
    """
    names() { gzip -cd "\$1" | awk 'NR % 4 == 1 { sub(/[ \\t].*/, ""); sub(/\\/[12]\$/, ""); print }'; }
    mkfifo n1 n2
    names ${r1} > n1 & p1=\$!
    names ${r2} > n2 & p2=\$!
    status=0
    paste n1 n2 | awk -F'\\t' '
        \$1 != \$2 { printf "ERROR: ${meta.id}: read pair %d differs: R1 \\"%s\\", R2 \\"%s\\"\\n", NR, \$1, \$2 > "/dev/stderr"; bad = 1; exit }
        END {
            if (bad) exit 1
            if (NR == 0) { print "ERROR: ${meta.id}: FASTQ files contain no reads" > "/dev/stderr"; exit 1 }
            print NR
        }' > ${meta.id}.pairs.txt || status=1
    [ "\$status" -eq 0 ] || exit 1
    wait \$p1 || { echo "ERROR: ${meta.id}: cannot read ${r1.name}" >&2; exit 1; }
    wait \$p2 || { echo "ERROR: ${meta.id}: cannot read ${r2.name}" >&2; exit 1; }
    """
}
