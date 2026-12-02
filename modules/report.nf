/*
 * Run-level reporting.
 */

process MULTIQC {
    label 'process_low'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path 'fastp/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data', emit: data

    script:
    """
    multiqc --force --no-ansi .
    """
}

process COLLECT_VERSIONS {
    label 'process_low'
    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path versions

    output:
    path 'software_versions.yml'

    script:
    // Every task emits the same block for its process, so keep the first copy
    // of each process rather than sorting lines and breaking the nesting.
    """
    awk '/^"/ {keep = !seen[\$0]++} keep' ${versions} > software_versions.yml
    """
}

process MERGE_CONSENSUS {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path consensus

    output:
    path 'all_consensus.fa', emit: fasta

    script:
    """
    cat ${consensus} > all_consensus.fa
    """
}
