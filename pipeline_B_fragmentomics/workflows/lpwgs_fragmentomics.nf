// pipeline_B_fragmentomics/workflows/lpwgs_fragmentomics.nf
//
// LP-WGS cfDNA — extracts all non-methylation signals from
// a single standard WGS alignment. This is the most
// cost-effective cfDNA liquid biopsy approach.
//
// Signal overview:
// ┌─────────────────┬────────────────────────────────────────────┐
// │ Signal          │ Tool / method                              │
// ├─────────────────┼────────────────────────────────────────────┤
// │ Fragment size   │ Python/pysam: insert size from TLEN field  │
// │ DELFI ratio     │ Python: S/L ratio per 5Mb window           │
// │ End motifs      │ Python: 4-mer at 5' fragment ends          │
// │ WPS             │ Python: windowed protection score at TSS   │
// │ CNV/tumor frac  │ ichorCNA: HMM on 1Mb read depth bins       │
// │ Griffin         │ Python: GC-corrected TFBS nucleosome prof  │
// │ Somatic SNVs    │ Mutect2: low-VAF cfDNA mode                │
// │ Transcriptome   │ Python: promoter fragmentation entropy     │
// └─────────────────┴────────────────────────────────────────────┘

include { FASTQC              } from '../../shared/modules/fastqc'
include { TRIM_GALORE         } from '../../shared/modules/trim_galore'
include { BWA_MEM2_ALIGN      } from '../modules/bwa_mem2_align'
include { FRAGMENT_FEATURES   } from '../modules/fragment_features'
include { ICHORCNA            } from '../modules/ichorcna'
include { GRIFFIN             } from '../modules/griffin'
include { EPICSEQ             } from '../modules/epicseq'
include { MUTECT2_LPWGS       } from '../modules/mutect2_lpwgs'
include { EMIT_UNIFIED_MANIFEST } from '../../shared/modules/emit_unified_manifest'
include { MULTIQC             } from '../../shared/modules/multiqc'

workflow LPWGS_FRAGMENTOMICS {
    take:
    ch_reads

    main:

    // ── QC + trimming ──────────────────────────────────────────────────────
    FASTQC(ch_reads)
    TRIM_GALORE(ch_reads)

    // ── Standard WGS alignment ────────────────────────────────────────────
    // BWA-MEM2: 3x faster than BWA-MEM with identical results.
    // Important cfDNA-specific flags:
    //   -Y: soft-clip supplementary alignments (short fragments span junctions)
    //   Mark but DON'T remove duplicates — short cfDNA duplicates may be real
    BWA_MEM2_ALIGN(TRIM_GALORE.out.trimmed_reads)

    // ── Signal 1+2+3+4: Fragment features (all in one Python process) ──────
    // Extracts from paired-end BAM in a single pass for efficiency:
    //   1. Fragment length distribution + short/long ratio (DELFI)
    //   2. 4-mer end motif frequencies (nuclease activity)
    //   3. Windowed Protection Score at gene TSS regions (Snyder 2016)
    //   4. Promoter Fragmentation Entropy (EPIC-seq, Jiang 2020)
    FRAGMENT_FEATURES(BWA_MEM2_ALIGN.out.bam)

    // ── Signal 5: CNV + tumor fraction ─────────────────────────────────────
    // ichorCNA: best-in-class for LP-WGS ctDNA fraction estimation.
    // Uses 1Mb bins, GC correction, HMM with clonal/subclonal states.
    // Requires a panel of normals (PoN) from healthy donors for best
    // performance — we use the published hg38 PoN from Adalsteinsson 2017.
    ICHORCNA(BWA_MEM2_ALIGN.out.bam)

    // ── Signal 6: Chromatin state — Griffin nucleosome profiling ───────────
    // Griffin (Doebley 2022): GC-corrected coverage at known TFBS sites.
    // Depleted coverage at a TFBS = that TF is active in cells contributing
    // cfDNA = accessible chromatin = open promoter.
    // Requires a BED file of TFBS sites (CRC-specific + blood reference).
    // Can work at 0.1x coverage by aggregating across thousands of sites.
    if (params.run_griffin) {
        ch_sites = Channel.fromPath(params.griffin_sites ?: "${projectDir}/assets/crc_tfbs_sites.bed")
        GRIFFIN(BWA_MEM2_ALIGN.out.bam, ch_sites)
        ch_griffin_out = GRIFFIN.out.profiles
    } else {
        ch_griffin_out = Channel.empty()
    }

    // ── Signal 7: Somatic mutations (LP-WGS mode) ─────────────────────────
    // At 1-5x coverage, somatic SNV calling is low-sensitivity but
    // can detect hotspot mutations (KRAS G12, TP53) at high VAF.
    // Mutect2 in --tumor-only mode with:
    //   --af-of-alleles-not-in-resource 1e-6 (ultra-low prior for cfDNA)
    //   Panel of normals to filter germline + sequencing artifacts
    if (params.run_somatic) {
        MUTECT2_LPWGS(BWA_MEM2_ALIGN.out.bam)
        ch_somatic_out = MUTECT2_LPWGS.out.summary
    } else {
        ch_somatic_out = Channel.value(null)
    }

    // ── Signal 8: Transcriptome inference (EPIC-seq approach) ─────────────
    // Promoter Fragmentation Entropy (PFE) per gene:
    //   - Active gene promoters have nucleosome-free regions
    //   - cfDNA from those regions is MORE fragmented (higher entropy)
    //   - Silenced promoters have stable nucleosomes → lower entropy
    // Computed inside FRAGMENT_FEATURES module (same BAM scan)
    // Output: PFE per gene → correlates with RNA expression level

    // ── Emit unified schema ───────────────────────────────────────────────
    // Populates all fragmentomics + CNV + chromatin fields.
    // methylation fields will be NA (not measured in Pipeline B).
    EMIT_UNIFIED_MANIFEST(
        ch_reads.map { meta, reads -> meta },
        Channel.value(null),           // no methylation file
        FRAGMENT_FEATURES.out.summary_json,
        ICHORCNA.out.params,
        ch_somatic_out,
        Channel.value("B"),
        Channel.value("lpwgs")
    )

    // ── MultiQC ───────────────────────────────────────────────────────────
    ch_qc_files = Channel.empty()
        .mix(FASTQC.out.zip)
        .mix(TRIM_GALORE.out.log)
        .mix(BWA_MEM2_ALIGN.out.flagstat)
        .collect()
    MULTIQC(ch_qc_files)

    emit:
    fragment_features = FRAGMENT_FEATURES.out.all_tsv
    ichorcna_params   = ICHORCNA.out.params
    griffin_profiles  = ch_griffin_out
    unified_manifest  = EMIT_UNIFIED_MANIFEST.out.tsv
}
