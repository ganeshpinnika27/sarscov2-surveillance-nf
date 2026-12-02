/*
 * Lineage and clade assignment.
 */

process NEXTCLADE_DATASET {
    label 'process_low'
    storeDir "${projectDir}/data/raw/nextclade"

    output:
    path 'dataset', emit: dataset

    script:
    // storeDir caches the dataset outside the work directory so repeated runs
    // do not re-download it, and the pinned tag keeps calls reproducible.
    """
    nextclade dataset get \\
        --name ${params.nextclade_dataset} \\
        --tag ${params.nextclade_tag} \\
        --output-dir dataset
    """
}

process NEXTCLADE {
    label 'process_medium'
    publishDir "${params.outdir}/nextclade", mode: 'copy'

    input:
    path consensus
    path dataset

    output:
    path 'nextclade.tsv', emit: tsv
    path 'versions.yml', emit: versions

    script:
    """
    cat ${consensus} > all_consensus.fa
    nextclade run \\
        --input-dataset ${dataset} \\
        --output-tsv nextclade.tsv \\
        --jobs ${task.cpus} \\
        all_consensus.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        nextclade: \$(nextclade --version | sed 's/nextclade //')
        nextclade_dataset: ${params.nextclade_tag}
    END_VERSIONS
    """
}

process PANGOLIN {
    label 'process_medium'
    publishDir "${params.outdir}/pangolin", mode: 'copy'

    input:
    path consensus

    output:
    path 'pangolin.csv', emit: csv
    path 'versions.yml', emit: versions

    script:
    """
    cat ${consensus} > all_consensus.fa
    pangolin all_consensus.fa \\
        --outfile pangolin.csv \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pangolin: \$(pangolin --version | sed 's/pangolin //')
        pangolin_data: \$(pangolin --all-versions | grep '^pangolin-data' | sed 's/pangolin-data: //')
        constellations: \$(pangolin --all-versions | grep '^constellations' | sed 's/constellations: //')
    END_VERSIONS
    """
}
