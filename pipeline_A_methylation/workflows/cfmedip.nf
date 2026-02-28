// pipeline_A_methylation/workflows/cfmedip.nf
//
// cfMeDIP-seq workflow
// ─────────────────────────────────────────────────────────────
// cfMeDIP-seq (cell-free Methylated DNA Immunoprecipitation +
// sequencing) uses an anti-5mC antibody to ENRICH methylated
// cfDNA before sequencing.
//
// Key differences from WGBS-cfDNA:
//   - NO bisulfite treatment (aligner = BWA-MEM2, not Bismark)
//   - Enrichment: only methylated regions are sequenced deeply
//   - Lower cost than WGBS (can use shallower sequencing)
//   - Coverage is PROPORTIONAL to methylation level
//   - Cannot call somatic SNVs (no sequence-level C→T info)
//   - Fragment size STILL informative from paired-end BAM
//
// Reference: Shen et al. 2018 Nature (cfMeDIP-seq method paper)
// ─────────────────────────────────────────────────────────────

include { FASTQC              } from '../../shared/modules/fastqc'
include { TRIM_GALORE         } from '../../shared/modules/trim_galore'
include { BWA_MEM2_ALIGN      } from '../modules/bwa_mem2_align_cfmedip'
include { MEDESTRAND          } from '../modules/medestrand'
include { FRAGMENT_FEATURES_FROM_BAM } from '../modules/fragment_features_bam'
include { ICHORCNA            } from '../modules/ichorcna_from_bismark'
include { EMIT_UNIFIED_MANIFEST } from '../../shared/modules/emit_unified_manifest'
include { MULTIQC             } from '../../shared/modules/multiqc'

workflow CFMEDIP_WORKFLOW {
    take:
    ch_reads

    main:

    FASTQC(ch_reads)
    TRIM_GALORE(ch_reads)

    // ── Standard alignment (NOT bisulfite) ────────────────────────────────
    // cfMeDIP does not use bisulfite. DNA is immunoprecipitated intact.
    // We align to the reference genome normally with BWA-MEM2.
    BWA_MEM2_ALIGN(TRIM_GALORE.out.trimmed_reads)

    // ── Signal 1: Methylation quantification via MeDEStrand ───────────────
    // MeDEStrand accounts for:
    //   a) CpG density bias (dense CpG islands are over-enriched by IP)
    //   b) Input normalization (requires matched input/WGS sample)
    //   c) Strand bias correction
    // Output: methylation score per 300bp bin → analogous to beta value
    MEDESTRAND(
        BWA_MEM2_ALIGN.out.bam,
        params.cfmedip_input_bam ?: null   // matched non-IP input for normalization
    )

    // ── Signal 2: Fragment features ───────────────────────────────────────
    // cfMeDIP BAM contains size information just like LP-WGS.
    // However, interpret cautiously: fragment size distribution is biased
    // by the IP enrichment — short fragments near antibody-bound CpGs
    // may be over-represented vs long ones.
    FRAGMENT_FEATURES_FROM_BAM(BWA_MEM2_ALIGN.out.bam)

    // ── Signal 3: CNV / tumor fraction ────────────────────────────────────
    // ichorCNA can run on cfMeDIP BAMs but with important caveats:
    //   - Coverage is NOT uniform (it's enrichment-based)
    //   - Need to mask CpG island regions for CNV calling
    //   - Tumor fraction estimates less reliable than LP-WGS
    ICHORCNA(BWA_MEM2_ALIGN.out.bam)

    // ── Emit unified schema ───────────────────────────────────────────────
    EMIT_UNIFIED_MANIFEST(
        ch_reads.map { meta, reads -> meta },
        MEDESTRAND.out.methylation_bins,
        FRAGMENT_FEATURES_FROM_BAM.out.summary_json,
        ICHORCNA.out.params,
        Channel.value(null),    // no somatic SNVs from cfMeDIP
        Channel.value("A"),
        Channel.value("cfmedip")
    )

    ch_qc_files = Channel.empty()
        .mix(FASTQC.out.zip)
        .mix(TRIM_GALORE.out.log)
        .mix(BWA_MEM2_ALIGN.out.flagstat)
        .collect()
    MULTIQC(ch_qc_files)

    emit:
    methylation_bins  = MEDESTRAND.out.methylation_bins
    fragment_json     = FRAGMENT_FEATURES_FROM_BAM.out.summary_json
    ichorcna_params   = ICHORCNA.out.params
    unified_manifest  = EMIT_UNIFIED_MANIFEST.out.tsv
}
