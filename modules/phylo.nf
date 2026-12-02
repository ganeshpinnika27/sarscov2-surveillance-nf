/*
 * Alignment, SNP distances and tree building for outbreak samples.
 */

process MAFFT_ALIGN {
    label 'process_high'
    publishDir "${params.outdir}/phylo", mode: 'copy'

    input:
    path consensus
    path reference

    output:
    path 'alignment.fa', emit: alignment
    path 'versions.yml', emit: versions

    script:
    // --keeplength pins every sequence to the reference coordinate frame, so
    // column positions stay comparable to Wuhan-1 and any insertion relative
    // to it is dropped rather than shifting every downstream position.
    //
    // --add, not --addfragments: these are full-length genomes. --addfragments
    // is for short reads and runs a far more expensive placement search, which
    // on 63 complete genomes takes orders of magnitude longer for no benefit.
    """
    cat ${consensus} > all_consensus.fa
    mafft --thread ${task.cpus} --keeplength --add all_consensus.fa \\
        ${reference} > alignment.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mafft: \$(mafft --version 2>&1 | sed 's/^v//' | cut -d' ' -f1)
    END_VERSIONS
    """
}

process SNP_DISTANCES {
    label 'process_low'
    publishDir "${params.outdir}/phylo", mode: 'copy'

    input:
    path alignment

    output:
    path 'snp_distances.tsv', emit: tsv

    script:
    """
    snp_distance.py --alignment ${alignment} --out snp_distances.tsv
    """
}

process IQTREE {
    label 'process_high'
    publishDir "${params.outdir}/phylo", mode: 'copy'

    input:
    path alignment

    output:
    path 'outbreak.treefile', emit: tree
    path 'outbreak.iqtree', emit: report
    path 'versions.yml', emit: versions

    script:
    // SARS-CoV-2 outbreak alignments have very few variable sites, so iqtree
    // is told to keep going rather than exit on near-identical sequences.
    """
    iqtree -s ${alignment} \\
        -m ${params.tree_model} \\
        -B ${params.tree_bootstrap} \\
        -T ${task.cpus} \\
        --prefix outbreak \\
        --seqtype DNA \\
        --quiet \\
        --keep-ident

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iqtree: \$(iqtree --version | head -1 | sed 's/.*version //' | cut -d' ' -f1)
    END_VERSIONS
    """
}
