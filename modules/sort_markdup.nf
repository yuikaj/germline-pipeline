// Check the aligner's header, then sort by coordinate and mark duplicates.
process SORT_MARKDUP {
    tag "${meta.id}"
    label 'bwa_samtools'

    input:
    tuple val(meta), path(unsorted)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "${meta.id}.{markdup,flagstat}.txt", emit: stats

    script:
    def sortThreads = Math.max(1, task.cpus - 1)
    def sortMemory  = Math.max(256, (task.memory.toMega() * 0.6 / task.cpus) as int)
    """
    samtools view -H ${unsorted} > header.sam
    awk -F'\\t' -v s='${meta.id}' '
        \$1 == "@RG" { n++; ok = 0; for (i = 2; i <= NF; i++) if (\$i == "SM:" s) ok = 1; if (!ok) bad = 1 }
        END { exit (n == 0 || bad) }' header.sam || {
        echo "ERROR: ${meta.id}: BAM read groups are missing or do not have SM:${meta.id}" >&2; exit 1; }
    awk -F'\\t' '\$1 == "@SQ" { for (i = 2; i <= NF; i++) { if (\$i ~ /^SN:/) n = substr(\$i, 4); if (\$i ~ /^LN:/) l = substr(\$i, 4) } print n "\\t" l }' header.sam > bam_contigs.tsv
    cut -f1,2 ${fai} | cmp -s - bam_contigs.tsv || {
        echo "ERROR: ${meta.id}: BAM contigs differ from ${fasta.name}. Is the bwa index for another reference?" >&2; exit 1; }

    samtools fixmate -u -m ${unsorted} - \\
        | samtools sort -@ ${sortThreads} -m ${sortMemory}M -u -T sort_tmp - \\
        | samtools markdup -@ ${sortThreads} -T markdup_tmp -f ${meta.id}.markdup.txt --write-index \\
            - ${meta.id}.bam##idx##${meta.id}.bam.bai
    samtools flagstat ${meta.id}.bam > ${meta.id}.flagstat.txt
    """
}
