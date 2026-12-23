process SUMMARIZE_EVAL {
    label 'multiqc'

    input:
    path dirs

    output:
    path 'metrics_mqc.tsv', emit: tsv

    script:
    """
    summarize_vcfeval.py ${dirs} > metrics_mqc.tsv
    """
}
