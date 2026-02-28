#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// ============================================================
// Pipeline A — cfDNA Methylation
// Assays: WGBS-cfDNA (bisulfite + WGS) | cfMeDIP-seq
// Signals: Methylation · Somatic mutations · Fragmentomics
//          (fragmentomics extracted from WGBS BAM as a bonus)
// ============================================================

include { WGBS_CFDNA_WORKFLOW } from './workflows/wgbs_cfdna'
include { CFMEDIP_WORKFLOW    } from './workflows/cfmedip'

def valid_assays = ['wgbs_cfdna', 'cfmedip']
if (!valid_assays.contains(params.assay)) {
    error "Pipeline A --assay must be one of: ${valid_assays.join(', ')}"
}

log.info """
╔══════════════════════════════════════════════════════════════╗
║   cfDNA Pipeline A — Methylation                             ║
║   Assay    : ${params.assay.padRight(48)}║
║   Signals  : methylation · somatic_snvs · fragmentomics      ║
║   Input    : ${params.input.padRight(48)}║
║   Output   : ${params.outdir.padRight(48)}║
╚══════════════════════════════════════════════════════════════╝
NOTE: Pipeline A uses BISULFITE-AWARE alignment (Bismark).
      cfDNA fragment features are ALSO extracted from the
      same BAM to populate the unified schema.
""".stripIndent()

workflow {
    ch_reads = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                id          : row.sample,
                group       : row.group       ?: 'unknown',
                cancer_type : row.cancer_type ?: null,
                stage       : row.stage       ?: null,
                assay       : params.assay
            ]
            def reads = row.fastq_2
                ? [file(row.fastq_1, checkIfExists: true),
                   file(row.fastq_2, checkIfExists: true)]
                : [file(row.fastq_1, checkIfExists: true)]
            [meta, reads]
        }

    if (params.assay == 'wgbs_cfdna') {
        WGBS_CFDNA_WORKFLOW(ch_reads)
    } else if (params.assay == 'cfmedip') {
        CFMEDIP_WORKFLOW(ch_reads)
    }
}

workflow.onComplete {
    log.info """
    ─────────────────────────────────────────────────────────
    Pipeline A complete: ${workflow.success ? '✓ SUCCESS' : '✗ FAILED'}
    Duration : ${workflow.duration}
    Schema output: ${params.outdir}/unified_manifest.tsv
    ─────────────────────────────────────────────────────────
    Next: Run Pipeline B, then downstream integration:
      Rscript -e "rmarkdown::render('downstream/notebooks/Multimodal_Integration_Report.Rmd')"
    ─────────────────────────────────────────────────────────
    """.stripIndent()
}
