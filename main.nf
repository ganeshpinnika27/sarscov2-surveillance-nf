#!/usr/bin/env nextflow
/*
 * SARS-CoV-2 genomic surveillance pipeline
 *
 *   reads -> trimming -> alignment -> primer trimming -> variants and consensus
 *         -> sample QC -> lineage and clade assignment -> outbreak tree -> report
 *
 * Samples carry their own primer scheme, so amplicon and metagenomic runs can
 * be processed in one batch, which is what a real surveillance lab receives.
 */

nextflow.enable.dsl = 2

include { FASTP; MINIMAP2_ALIGN; IVAR_TRIM          } from './modules/reads'
include { IVAR_VARIANTS; IVAR_CONSENSUS             } from './modules/consensus'
include { MERGE_QC                                  } from './modules/consensus'
include { NEXTCLADE_DATASET; NEXTCLADE; PANGOLIN    } from './modules/lineage'
include { MAFFT_ALIGN; SNP_DISTANCES; IQTREE        } from './modules/phylo'
include { MULTIQC; COLLECT_VERSIONS; MERGE_CONSENSUS } from './modules/report'

def helpMessage() {
    log.info """
    Usage:
      nextflow run main.nf -profile local --input samplesheet.csv --outdir results

    Required:
      --input          CSV with columns: sample,dataset,primer_scheme,fastq_1,fastq_2
                       fastq_2 may be empty for single-end runs.

    Main options:
      --outdir             output directory (default: results)
      --reference          reference FASTA (default: Wuhan-1, NC_045512.2)
      --primer_dir         directory of <scheme>.primer.bed files
      --min_depth          minimum depth for a consensus base (default: ${params.min_depth})
      --consensus_freq     allele frequency to fix a base (default: ${params.consensus_freq})
      --min_completeness   percent non-N required to pass QC (default: ${params.min_completeness})
      --skip_tree          skip the outbreak alignment and tree
    """.stripIndent()
}

workflow {
    if (!params.input) {
        helpMessage()
        error 'Missing required parameter: --input'
    }

    reference = file(params.reference, checkIfExists: true)
    gff       = file(params.gff, checkIfExists: true)

    // ---- input ------------------------------------------------------------
    // Each row becomes a meta map plus its read files. A sample whose primer
    // scheme has no BED file is still processed, but is flagged so the report
    // can say its primers were left in place.
    samples = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def reads = row.fastq_2?.trim()
                ? [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]
                : [file(row.fastq_1, checkIfExists: true)]
            def scheme = (row.primer_scheme ?: 'unknown').trim()
            def bed    = file("${params.primer_dir}/${scheme}.primer.bed")
            def meta   = [
                id             : row.sample,
                dataset        : row.dataset ?: 'unknown',
                primer_scheme  : scheme,
                library        : (row.library ?: 'amplicon').trim(),
                single_end     : reads.size() == 1,
                primers_trimmed: bed.exists()
            ]
            tuple(meta, reads, bed)
        }

    reads_in = samples.map { meta, reads, bed -> tuple(meta, reads) }
    beds     = samples.map { meta, reads, bed -> tuple(meta.id, bed) }

    // ---- read processing and alignment ------------------------------------
    FASTP(reads_in)
    MINIMAP2_ALIGN(FASTP.out.reads, reference)

    // Split on whether a primer BED is available for the sample's scheme.
    aligned = MINIMAP2_ALIGN.out.bam
        .map { meta, bam, bai -> tuple(meta.id, meta, bam, bai) }
        .join(beds)
        .map { id, meta, bam, bai, bed -> tuple(meta, bam, bai, bed) }
        .branch {
            amplicon: it[0].primers_trimmed
            other   : true
        }

    IVAR_TRIM(aligned.amplicon)

    // Metagenomic and unknown-scheme samples carry on with the untrimmed BAM.
    ready_bams = IVAR_TRIM.out.bam
        .mix(aligned.other.map { meta, bam, bai, bed -> tuple(meta, bam, bai) })

    // ---- variants, consensus and QC ---------------------------------------
    IVAR_VARIANTS(ready_bams, reference, gff)
    IVAR_CONSENSUS(ready_bams, reference)

    // QC is produced by IVAR_CONSENSUS itself, from the same alignment.
    MERGE_QC(IVAR_CONSENSUS.out.qc.map { meta, tsv -> tsv }.collect())

    // ---- lineage assignment ------------------------------------------------
    // The consensus channel feeds three things. multiMap splits it explicitly
    // into one branch per consumer, rather than relying on the same channel
    // being read several times.
    IVAR_CONSENSUS.out.fasta
        .multiMap { meta, fa ->
            everything: fa
            per_sample: tuple(meta, fa)
        }
        .set { consensus }

    all_consensus = consensus.everything.collect()
    MERGE_CONSENSUS(all_consensus)

    NEXTCLADE_DATASET()
    NEXTCLADE(all_consensus, NEXTCLADE_DATASET.out.dataset)
    PANGOLIN(all_consensus)

    // ---- outbreak phylogeny ------------------------------------------------
    // Only the outbreak dataset gets a tree; lineage panels are unrelated
    // samples and a tree of them would mean nothing.
    outbreak_consensus = consensus.per_sample
        .filter { meta, fa -> meta.dataset == 'boston' }
        .map { meta, fa -> fa }
        .collect(sort: true)

    if (!params.skip_tree) {
        MAFFT_ALIGN(outbreak_consensus, reference)
        SNP_DISTANCES(MAFFT_ALIGN.out.alignment)
        IQTREE(MAFFT_ALIGN.out.alignment)
    }

    // ---- reporting ---------------------------------------------------------
    MULTIQC(FASTP.out.json.map { meta, json -> json }.collect())

    versions = FASTP.out.versions
        .mix(MINIMAP2_ALIGN.out.versions, IVAR_TRIM.out.versions,
             IVAR_VARIANTS.out.versions, IVAR_CONSENSUS.out.versions,
             NEXTCLADE.out.versions, PANGOLIN.out.versions)
        .collectFile(name: 'collected_versions.yml')
    COLLECT_VERSIONS(versions)
}
