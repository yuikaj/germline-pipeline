// Restrict the truth set to the region and check that it belongs to this reference.
process PREPARE_TRUTH {
    tag "${region}"
    label 'bcftools'

    input:
    path vcf, stageAs: 'input/*'
    path bed, stageAs: 'input/*'
    tuple path(fasta), path(fai), path(dict)
    val region

    output:
    tuple path('truth.vcf.gz'), path('truth.vcf.gz.tbi'), path('truth.bed'), emit: truth

    script:
    """
    contig=\$(echo '${region}' | sed -E 's/:[0-9]+-[0-9]+\$//')
    cut -f1 ${fai} | grep -qxF "\$contig" || {
        echo "ERROR: region ${region} is not in reference ${fasta.name}" >&2; exit 1; }
    awk -v c="\$contig" '\$1 == c' ${bed} > truth.bed
    [ -s truth.bed ] || {
        echo "ERROR: truth BED has no intervals on \$contig. Is it for another reference?" >&2; exit 1; }
    awk -v c="\$contig" 'NR == FNR { if (\$1 == c) len = \$2; next } \$3 > len { exit 1 }' ${fai} truth.bed || {
        echo "ERROR: truth BED extends past the end of \$contig in ${fasta.name}" >&2; exit 1; }

    # Truth records with a FILTER value are assembly gaps or problems. Drop them here, because
    # vcfeval would otherwise use them only when it is told to ignore FILTER in the calls.
    bcftools view -f .,PASS -t '${region}' ${vcf} -Oz -o truth.vcf.gz -W=tbi
    [ "\$(bcftools index -n truth.vcf.gz)" -gt 0 ] || {
        echo "ERROR: truth VCF has no variants in ${region}" >&2; exit 1; }
    # Stops at the first record whose REF allele differs from the reference sequence.
    bcftools norm --check-ref e -f ${fasta} truth.vcf.gz -Ou -o /dev/null || {
        echo "ERROR: truth VCF does not match reference ${fasta.name}" >&2; exit 1; }
    """
}
