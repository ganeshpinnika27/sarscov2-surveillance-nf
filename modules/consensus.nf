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
    // -aa keeps zero-depth positions so the output covers the whole genome,
    // and -B turns off BAQ, which otherwise penalises real amplicon variants.
    """
    # Restrict the pileup to the reference sequence. Metagenomic libraries are
    # mostly host RNA, so their BAMs carry millions of unmapped reads; without
    # a region the pileup streams every one of them. Naming the region lets the
    # BAM index seek straight to the mapped block instead.
    REGION=\$(head -1 ${reference} | sed 's/^>//' | cut -d' ' -f1)

    samtools mpileup -aa -A -d ${params.mpileup_depth} -B -Q 0 -r "\$REGION" --reference ${reference} ${bam} \\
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
    tuple val(meta), path("${meta.id}.qc.tsv"), emit: qc
    path 'versions.yml', emit: versions

    script:
    // Consensus calling and per-sample QC happen in one task on purpose. Both
    // read the same alignment, and splitting them meant carrying the BAM and
    // the consensus to a later process through two channels that are each
    // consumed more than once, which did not reliably emit. One task that
    // reads the BAM once is simpler and cannot get out of step.
    //
    // Positions below min_depth become N rather than reference, so missing
    // data is never silently filled in with Wuhan-1 bases.
    """
    # Restrict the pileup to the reference sequence. Metagenomic libraries are
    # mostly host RNA, so their BAMs carry millions of unmapped reads; without
    # a region the pileup streams every one of them. Naming the region lets the
    # BAM index seek straight to the mapped block instead.
    REGION=\$(head -1 ${reference} | sed 's/^>//' | cut -d' ' -f1)

    samtools mpileup -aa -A -d ${params.mpileup_depth} -Q 0 -r "\$REGION" --reference ${reference} ${bam} \\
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

    # Per-sample QC from the same alignment.
    samtools depth -aa -d ${params.mpileup_depth} -r "\$REGION" ${bam} > ${meta.id}.depth.txt
    samtools flagstat ${bam} > ${meta.id}.flagstat.txt

    sample_qc.py \\
        --sample ${meta.id} \\
        --dataset ${meta.dataset} \\
        --primer-scheme '${meta.primer_scheme}' \\
        --primers-trimmed ${meta.primers_trimmed} \\
        --library ${meta.library} \\
        --depth ${meta.id}.depth.txt \\
        --flagstat ${meta.id}.flagstat.txt \\
        --consensus ${meta.id}.consensus.fa \\
        --min-depth ${params.min_depth} \\
        --min-completeness ${params.min_completeness} \\
        --min-mean-depth ${params.min_mean_depth} \\
        --out ${meta.id}.qc.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -1 | sed 's/iVar version //')
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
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
