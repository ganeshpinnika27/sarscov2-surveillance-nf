/*
 * Variant calling, consensus genome and per-sample QC.
 */

process IVAR_VARIANTS {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path reference
    path gff

    output:
    tuple val(meta), path("${meta.id}.variants.tsv"), emit: tsv
    path 'versions.yml', emit: versions

    script:
    // -aa keeps zero-depth positions, -d 0 removes the depth cap and -B turns
    // off BAQ, which otherwise penalises real amplicon variants.
    """
    samtools mpileup -aa -A -d 0 -B -Q 0 --reference ${reference} ${bam} \\
        | ivar variants \\
            -p ${meta.id}.variants \\
            -q ${params.min_base_quality} \\
            -t ${params.variant_freq} \\
            -m ${params.min_depth} \\
            -r ${reference} \\
            -g ${gff}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -1 | sed 's/iVar version //')
    END_VERSIONS
    """
}

process IVAR_CONSENSUS {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/consensus", mode: 'copy', pattern: '*.fa'

    input:
    tuple val(meta), path(bam), path(bai)
    path reference

    output:
    tuple val(meta), path("${meta.id}.consensus.fa"), emit: fasta
    path 'versions.yml', emit: versions

    script:
    // Positions below min_depth become N rather than reference, so missing
    // data is never silently filled in with Wuhan-1 bases.
    """
    samtools mpileup -aa -A -d 0 -Q 0 --reference ${reference} ${bam} \\
        | ivar consensus \\
            -p ${meta.id}.consensus \\
            -q ${params.min_base_quality} \\
            -t ${params.consensus_freq} \\
            -m ${params.min_depth} \\
            -n N

    # iVar names the sequence after the output prefix; use the sample id so the
    # alignment, the tree and the lineage tables all agree.
    awk -v id="${meta.id}" 'NR==1{print ">" id; next} {print}' \\
        ${meta.id}.consensus.fa > tmp && mv tmp ${meta.id}.consensus.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -1 | sed 's/iVar version //')
    END_VERSIONS
    """
}

process SAMPLE_QC {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai), path(consensus)

    output:
    tuple val(meta), path("${meta.id}.qc.tsv"), emit: qc
    path "${meta.id}.depth.txt", emit: depth

    script:
    """
    samtools depth -aa -d 0 ${bam} > ${meta.id}.depth.txt
    samtools flagstat ${bam} > ${meta.id}.flagstat.txt

    sample_qc.py \\
        --sample ${meta.id} \\
        --dataset ${meta.dataset} \\
        --primer-scheme '${meta.primer_scheme}' \\
        --primers-trimmed ${meta.primers_trimmed} \\
        --library ${meta.library} \\
        --depth ${meta.id}.depth.txt \\
        --flagstat ${meta.id}.flagstat.txt \\
        --consensus ${consensus} \\
        --min-depth ${params.min_depth} \\
        --min-completeness ${params.min_completeness} \\
        --min-mean-depth ${params.min_mean_depth} \\
        --out ${meta.id}.qc.tsv
    """
}

process MERGE_QC {
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path qc_files

    output:
    path 'qc_summary.tsv', emit: tsv

    script:
    """
    head -1 \$(ls ${qc_files} | head -1) > qc_summary.tsv
    for f in ${qc_files}; do tail -n +2 \$f >> qc_summary.tsv; done
    """
}
