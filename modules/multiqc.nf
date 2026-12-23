process MULTIQC {
    label 'multiqc'

    input:
    path 'qc/*'

    output:
    path 'multiqc_report.html', emit: html

    script:
    """
    export HOME=\$PWD MPLCONFIGDIR=\$PWD/mpl
    multiqc --no-version-check qc
    """
}
