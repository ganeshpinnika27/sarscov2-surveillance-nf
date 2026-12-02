/*
 * Read trimming and alignment.
 */

process FASTP {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/fastp", mode: 'copy', pattern: '*.{json,html}'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('trim_*.fastq.gz'), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"), emit: json
    path 'versions.yml', emit: versions

    script:
    // --cut_tail drops the low quality 3' end that otherwise inflates
    // mismatches near primer sites.
    def io = meta.single_end
        ? "-i ${reads[0]} -o trim_${meta.id}.fastq.gz"
        : "-i ${reads[0]} -I ${reads[1]} -o trim_${meta.id}_1.fastq.gz -O trim_${meta.id}_2.fastq.gz --detect_adapter_for_pe"
    """
    fastp ${io} \\
        --cut_tail --cut_mean_quality 20 \\
        --qualified_quality_phred 20 \\
        --length_required 50 \\
        --thread ${task.cpus} \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed 's/fastp //')
    END_VERSIONS
    """
}

process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)
    path reference

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path 'versions.yml', emit: versions

    script:
    // -ax sr is the short-read preset; secondary alignments are dropped so
    // depth reflects unique placement.
    """
    minimap2 -ax sr -t ${task.cpus} --secondary=no ${reference} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """
}

process IVAR_TRIM {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(bai), path(primer_bed)

    output:
    tuple val(meta), path("${meta.id}.trim.bam"), path("${meta.id}.trim.bam.bai"), emit: bam
    path 'versions.yml', emit: versions

    script:
    // -e keeps reads that carry no primer, which matters when a scheme is only
    // partly applied. -q 20 -m 30 are the iVar defaults for quality and length.
    """
    ivar trim -i ${bam} -b ${primer_bed} -p ${meta.id}.trim.unsorted -e -q 20 -m 30
    samtools sort -@ ${task.cpus} -o ${meta.id}.trim.bam ${meta.id}.trim.unsorted.bam
    samtools index ${meta.id}.trim.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -1 | sed 's/iVar version //')
    END_VERSIONS
    """
}
