#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// ============================================================
// Pipeline B — LP-WGS cfDNA Fragmentomics
// Assay: Low-pass WGS of plasma cfDNA (0.1–5x, no bisulfite)
// Signals: Fragmentomics · CNV/tumor fraction · Chromatin state
//          · Somatic mutations · Transcriptome inference
//
// NO methylation signal — use Pipeline A for that.
// This pipeline extracts everything EXCEPT methylation from
// a standard (non-bisulfite) WGS alignment.
// ============================================================

include { LPWGS_FRAGMENTOMICS } from './workflows/lpwgs_fragmentomics'

log.info """
╔══════════════════════════════════════════════════════════════╗
║   cfDNA Pipeline B — LP-WGS Fragmentomics                    ║
║   Signals  : fragmentomics · CNV · chromatin · mutations      ║
║             · transcriptome inference                         ║
║   Input    : ${params.input.padRight(48)}║
║   Output   : ${params.outdir.padRight(48)}║
╚══════════════════════════════════════════════════════════════╝
NOTE: Pipeline B uses STANDARD alignment (BWA-MEM2).
      No bisulfite treatment — cannot measure methylation.
      Use Pipeline A (WGBS-cfDNA) for methylation signal.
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
                assay       : 'lpwgs'
            ]
            def reads = row.fastq_2
                ? [file(row.fastq_1, checkIfExists: true),
                   file(row.fastq_2, checkIfExists: true)]
                : [file(row.fastq_1, checkIfExists: true)]
            [meta, reads]
        }

    LPWGS_FRAGMENTOMICS(ch_reads)
}
