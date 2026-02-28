// pipeline_A_methylation/workflows/wgbs_cfdna.nf
//
// WGBS-cfDNA workflow
// ─────────────────────────────────────────────────────────────
// WGBS of cfDNA is bisulfite-treated plasma DNA sequenced to
// WGS depth (~10-30x). It is the richest single-assay cfDNA
// data type because you simultaneously get:
//   1. CpG methylation at single-base resolution
//   2. Fragment size/position (from paired-end insert sizes)
//   3. Somatic SNVs (with careful BS-aware calling)
//   4. CNV (from read depth)
//
// The challenge vs tissue WGBS:
//   - Input is nanogram-scale plasma DNA (vs microgram tissue)
//   - Mixtures of cell types → lower methylation signal per locus
//   - Bisulfite C→T must be distinguished from somatic C→T mutations
//   - Lower coverage per base than tissue
// ─────────────────────────────────────────────────────────────

include { FASTQC             } from '../../shared/modules/fastqc'
include { TRIM_GALORE        } from '../../shared/modules/trim_galore'
include { BISMARK_GENOME_PREP} from '../modules/bismark_genome_prep'
include { BISMARK_ALIGN      } from '../modules/bismark_align'
include { BISMARK_DEDUP      } from '../modules/bismark_dedup'
include { BISMARK_EXTRACT    } from '../modules/bismark_extract'
include { METHYLDACKEL       } from '../modules/methyldackel'
include { MUTECT2_CFDNA      } from '../modules/mutect2_cfDNA'
include { ICHORCNA           } from '../modules/ichorcna_from_bismark'
include { EMIT_UNIFIED_MANIFEST } from '../../shared/modules/emit_unified_manifest'
include { MULTIQC            } from '../../shared/modules/multiqc'

workflow WGBS_CFDNA_WORKFLOW {
    take:
    ch_reads   // [meta, [R1, R2]]

    main:

    // ── QC ────────────────────────────────────────────────────────────────
    FASTQC(ch_reads)

    // ── Trimming ──────────────────────────────────────────────────────────
    // WGBS cfDNA: use --rrbs mode if library is RRBS-based;
    // standard mode for WGBS. Short cfDNA fragments need
    // adapter trimming aggressively.
    TRIM_GALORE(ch_reads)

    // ── Bisulfite genome index ─────────────────────────────────────────────
    ch_genome = Channel.fromPath(params.fasta, checkIfExists: true)
    BISMARK_GENOME_PREP(ch_genome)

    // ── Bisulfite-aware alignment ──────────────────────────────────────────
    // CRITICAL: Bismark handles the C→T / G→A conversion introduced by
    // bisulfite treatment. Standard BWA would mismap bisulfite-converted reads.
    // cfDNA-specific: --dovetail allows overlapping paired-end reads
    // (common for short cfDNA fragments < read length)
    BISMARK_ALIGN(
        TRIM_GALORE.out.trimmed_reads,
        BISMARK_GENOME_PREP.out.bismark_index
    )

    // ── Deduplication ─────────────────────────────────────────────────────
    // For cfDNA: dedup is debated. Short fragments tend to look like
    // duplicates even when they aren't. We dedup by default but track
    // duplication rate carefully.
    BISMARK_DEDUP(BISMARK_ALIGN.out.bam)

    // ── Signal 1: CpG methylation extraction ──────────────────────────────
    // Two tools in parallel — Bismark extractor for standard output,
    // MethylDackel for cleaner CpG calls with better overlap handling
    BISMARK_EXTRACT(BISMARK_DEDUP.out.bam)
    METHYLDACKEL(
        BISMARK_DEDUP.out.bam,
        ch_genome
    )

    // ── Signal 2: Fragment features from WGBS BAM ─────────────────────────
    // Fragment size/position is available from the bisulfite-aligned BAM.
    // We extract it here because WGBS-cfDNA gives you this "for free".
    // Note: fragment length distributions from bisulfite BAMs are valid
    // because insert size is unaffected by bisulfite conversion.
    FRAGMENT_FEATURES_FROM_BAM(BISMARK_DEDUP.out.bam)

    // ── Signal 3: Somatic mutation calling (BS-aware) ─────────────────────
    // The critical challenge in WGBS: every unmethylated C is converted to U
    // (read as T). A somatic C→T mutation at a non-CpG position looks
    // identical to bisulfite conversion. Mutect2 in BS mode handles this by:
    //   a) Only calling C→T mutations at CpG sites (where conversion is
    //      expected to be incomplete if methylated)
    //   b) Using the methylation level context to estimate BS conversion rate
    // For ultra-low VAF variants, use a panel of normals (healthy cfDNA)
    MUTECT2_CFDNA(
        BISMARK_DEDUP.out.bam,
        Channel.fromPath(params.mutect2_pon ?: "${projectDir}/assets/pon_placeholder.vcf.gz")
    )

    // ── Signal 4: CNV / tumor fraction (from WGBS BAM) ────────────────────
    // ichorCNA can run on WGBS BAMs but we must:
    //   a) Use only non-CpG positions for read depth (CpG sites have
    //      biased coverage from incomplete bisulfite conversion)
    //   b) Apply GC correction using WGBS-specific GC model
    ICHORCNA(BISMARK_DEDUP.out.bam)

    // ── Emit unified schema output ─────────────────────────────────────────
    // Collects all signal outputs → writes one row to unified_manifest.tsv
    EMIT_UNIFIED_MANIFEST(
        ch_reads.map { meta, reads -> meta },
        METHYLDACKEL.out.bedgraph,
        FRAGMENT_FEATURES_FROM_BAM.out.summary_json,
        ICHORCNA.out.params,
        MUTECT2_CFDNA.out.summary,
        Channel.value("A"),
        Channel.value("wgbs_cfdna")
    )

    // ── MultiQC ───────────────────────────────────────────────────────────
    ch_qc_files = Channel.empty()
        .mix(FASTQC.out.zip)
        .mix(TRIM_GALORE.out.log)
        .mix(BISMARK_ALIGN.out.report)
        .mix(BISMARK_EXTRACT.out.report)
        .collect()
    MULTIQC(ch_qc_files)

    emit:
    methylation_cov   = METHYLDACKEL.out.bedgraph
    bismark_cov       = BISMARK_EXTRACT.out.coverage
    fragment_json     = FRAGMENT_FEATURES_FROM_BAM.out.summary_json
    ichorcna_params   = ICHORCNA.out.params
    somatic_vcf       = MUTECT2_CFDNA.out.vcf
    unified_manifest  = EMIT_UNIFIED_MANIFEST.out.tsv
}
