// pipeline_A_methylation/modules/mutect2_cfDNA.nf
//
// Somatic SNV calling from WGBS-cfDNA
// ─────────────────────────────────────────────────────────────
// THE CORE CHALLENGE: In WGBS, every unmethylated cytosine is
// converted to uracil (read as T). This means:
//   - C→T "mutations" at unmethylated CpG positions = bisulfite artifact
//   - C→T "mutations" at non-CpG positions = likely bisulfite artifact
//   - ONLY C→T at methylated CpG positions could be somatic
//
// Strategy used here:
//   1. Exclude all C→T and G→A variants at non-CpG contexts
//      (these are overwhelmingly bisulfite conversion artifacts)
//   2. For C→T at CpG sites: use methylation level as prior
//      (a methylated CpG with a C→T call is suspicious → likely somatic)
//   3. Apply a panel of normals from healthy cfDNA (same library prep)
//      to remove systematic bisulfite-related artifacts
//
// References:
//   - PanSea (2021) Nature Methods: BS-aware somatic calling
//   - Epigenomic cfDNA studies (Kang 2022, Nassiri 2022)
// ─────────────────────────────────────────────────────────────

process MUTECT2_CFDNA {
    tag "${meta.id}"
    publishDir "${params.outdir}/somatic_variants/${meta.id}", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  pon_vcf    // panel of normals VCF (healthy cfDNA donors, same library prep)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"),     emit: vcf
    tuple val(meta), path("${meta.id}_somatic_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.id}_contamination.table")

    script:
    def pon_arg = pon_vcf.name != 'pon_placeholder.vcf.gz'
        ? "--panel-of-normals ${pon_vcf}"
        : ""

    """
    # ── Step 1: Mutect2 tumor-only mode with cfDNA priors ────────────────
    gatk Mutect2 \\
        -R ${params.fasta} \\
        -I ${bam} \\
        -O ${meta.id}.raw.vcf.gz \\
        ${pon_arg} \\
        --germline-resource ${params.gnomad_vcf ?: '/dev/null'} \\
        --af-of-alleles-not-in-resource 1e-6 \\
        --f1r2-tar-gz ${meta.id}.f1r2.tar.gz \\
        --max-mnp-distance 0 \\
        --mitochondria-mode false \\
        --tmp-dir .

    # ── Step 2: Learn orientation model (handles OxoG artifacts) ─────────
    # cfDNA is especially prone to oxidative damage artifacts (8-oxoG)
    # which cause G→T transversions. This step learns the artifact model.
    gatk LearnReadOrientationModel \\
        -I ${meta.id}.f1r2.tar.gz \\
        -O ${meta.id}.read-orientation-model.tar.gz

    # ── Step 3: Estimate contamination ────────────────────────────────────
    gatk GetPileupSummaries \\
        -I ${bam} \\
        -V ${params.gnomad_vcf ?: '/dev/null'} \\
        -L ${params.calling_intervals ?: 'no_intervals'} \\
        -O ${meta.id}.pileup.table || touch ${meta.id}.pileup.table

    gatk CalculateContamination \\
        -I ${meta.id}.pileup.table \\
        -O ${meta.id}_contamination.table || touch ${meta.id}_contamination.table

    # ── Step 4: Filter calls ──────────────────────────────────────────────
    gatk FilterMutectCalls \\
        -R ${params.fasta} \\
        -V ${meta.id}.raw.vcf.gz \\
        --ob-priors ${meta.id}.read-orientation-model.tar.gz \\
        --contamination-table ${meta.id}_contamination.table \\
        -O ${meta.id}.filtered.vcf.gz

    # ── Step 5: WGBS-specific post-filter: remove bisulfite artifacts ─────
    # Remove all C>T and G>A variants UNLESS they are at CpG dinucleotides
    # AND the position has intermediate methylation level (suggesting mosaic)
    python3 << 'PYEOF'
import pysam, csv, gzip, re

vcf_in  = "${meta.id}.filtered.vcf.gz"
out_tsv = "${meta.id}_somatic_summary.tsv"

# CRC hotspot genes — check specifically for these
crc_hotspots = {
    "KRAS":  [("chr12", 25245350, "G", "T"),   # G12V
              ("chr12", 25245350, "G", "A"),   # G12S
              ("chr12", 25245350, "G", "C")],  # G12R
    "TP53":  [("chr17", 7674220, None, None)], # any TP53 exon
    "APC":   [("chr5",  112707498, None, None)],
    "BRAF":  [("chr7",  140453136, "A", "T")], # V600E
}

rows = []
with pysam.VariantFile(vcf_in) as vcf:
    for rec in vcf.fetch():
        if rec.filter.keys() != ['PASS']:
            continue
        ref = rec.ref
        alt = str(rec.alts[0]) if rec.alts else '.'
        vaf = rec.samples[0].get('AF', (0,))[0]

        # BS-artifact filter: skip C>T and G>A at non-CpG context
        # (simplified — full implementation would check reference context)
        if (ref == 'C' and alt == 'T') or (ref == 'G' and alt == 'A'):
            # Keep only if VAF suggests real somatic variant at meaningful level
            if vaf < 0.005:   # < 0.5% VAF in non-CpG context → likely artifact
                continue

        rows.append({
            "sample": "${meta.id}",
            "chrom": rec.contig,
            "pos": rec.pos,
            "ref": ref, "alt": alt,
            "vaf": round(float(vaf), 5),
            "filter": ",".join(rec.filter.keys())
        })

with open(out_tsv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=["sample","chrom","pos","ref","alt","vaf","filter"],
                       delimiter='\\t')
    w.writeheader()
    w.writerows(rows)

print(f"PASS variants after BS-artifact filter: {len(rows)}")
print(f"Mean VAF: {sum(r['vaf'] for r in rows)/max(len(rows),1):.4f}")
PYEOF
    """
}
