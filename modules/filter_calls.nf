// Mark calls that fail a caller's filter rules. No record is removed: failing records get
// the rule's name in FILTER, so the same file serves filtered and unfiltered evaluation.
//
// A rule whose annotation is missing from a record does not fail that record.
// Sites with both SNP and indel alleles use the indel rules.
// The rules and their sources are listed in docs/preregistration.md.
process FILTER_CALLS {
    tag "${meta.id}.${meta.caller}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi), path(depth_summary)
    val region

    output:
    tuple val(meta), path("${meta.id}.${meta.caller}.filtered.vcf.gz"), path("${meta.id}.${meta.caller}.filtered.vcf.gz.tbi"), emit: vcf

    script:
    def contig = region.replaceFirst(/:\d+-\d+$/, '')
    def indel  = 'TYPE~"indel"'
    def snp    = 'TYPE!~"indel"'
    def rules  = [
        gatk: [
            ['QD2',               'INFO/QD < 2.0'],
            ['QUAL30',            'QUAL < 30.0'],
            ['SOR3',              "${snp} && INFO/SOR > 3.0"],
            ['FS60',              "${snp} && INFO/FS > 60.0"],
            ['MQ40',              "${snp} && INFO/MQ < 40.0"],
            ['MQRankSum-12.5',    "${snp} && INFO/MQRankSum < -12.5"],
            ['ReadPosRankSum-8',  "${snp} && INFO/ReadPosRankSum < -8.0"],
            ['FS200',             "${indel} && INFO/FS > 200.0"],
            ['ReadPosRankSum-20', "${indel} && INFO/ReadPosRankSum < -20.0"],
        ],
        bcftools: [
            ['QUAL20', 'QUAL < 20'],
            ['DP2x',   'INFO/DP > MAX_DEPTH'],
        ],
    ][meta.caller]
    def steps = rules.collect { name, expression ->
        "| bcftools filter -Ou -m + -s '${name}' -e '${expression}' -"
    }.join(' \\\n        ').replace('MAX_DEPTH', '\'"$max_depth"\'')
    """
    max_depth=\$(awk -v c='${contig}' '\$1 == c { print 2 * \$4 }' ${depth_summary})
    [ -n "\$max_depth" ] || { echo "ERROR: ${meta.id}: no mean depth for ${contig}" >&2; exit 1; }

    bcftools view -Ou ${vcf} \\
        ${steps} \\
        | bcftools view -Oz -o ${meta.id}.${meta.caller}.filtered.vcf.gz -W=tbi
    """
}
