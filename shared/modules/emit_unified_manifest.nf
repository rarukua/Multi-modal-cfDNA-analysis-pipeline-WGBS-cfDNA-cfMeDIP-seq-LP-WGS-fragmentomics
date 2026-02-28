// shared/modules/emit_unified_manifest.nf
//
// Writes one row to cfDNA_unified_manifest.tsv per sample.
// This is the output CONTRACT shared between Pipeline A and B.
// The downstream R analysis reads ONLY this file — it never
// needs to know which pipeline generated each row.

process EMIT_UNIFIED_MANIFEST {
    tag "${meta.id}"
    publishDir "${params.outdir}", mode: 'copy', saveAs: { "unified_manifest.tsv" }

    input:
    val  meta
    path methylation_file   // bedgraph/bins from Pipeline A, or null
    path fragment_json      // summary JSON from fragment_features module
    path ichorcna_params    // ichorCNA .params.txt
    path somatic_summary    // TSV from Mutect2, or null
    val  pipeline           // "A" or "B"
    val  assay_type         // "wgbs_cfdna", "cfmedip", or "lpwgs"

    output:
    path "${meta.id}_manifest_row.tsv", emit: tsv

    script:
    """
    python3 << 'PYEOF'
import json, csv, os, math

sample_id  = "${meta.id}"
group      = "${meta.group}"
pipeline   = "${pipeline}"
assay_type = "${assay_type}"

row = {
    # Identity
    "sample_id":              sample_id,
    "assay_type":             assay_type,
    "pipeline":               pipeline,
    "group":                  group,
    "cancer_type":            "${meta.cancer_type ?: 'NA'}",
    "stage":                  "${meta.stage ?: 'NA'}",

    # Methylation fields (Pipeline A only)
    "global_methylation_pct":    "NA",
    "cpgi_methylation_pct":      "NA",
    "mlh1_promoter_beta":        "NA",
    "cdkn2a_promoter_beta":      "NA",
    "cimp_class":                "NA",
    "n_hypermethylated_dmrs":    "NA",
    "tissue_of_origin_top1":     "NA",

    # Fragment features (both pipelines)
    "median_fragment_size":   "NA",
    "pct_short_frags":        "NA",
    "pct_long_frags":         "NA",
    "sl_ratio_global":        "NA",
    "sl_ratio_variance":      "NA",
    "end_motif_diversity_mds":"NA",

    # CNV + tumor fraction (both pipelines)
    "tumor_fraction":         "NA",
    "ploidy":                 "NA",
    "n_cnv_segments":         "NA",

    # Chromatin state (Pipeline B primary)
    "wps_mlh1_tss":           "NA",
    "griffin_tumor_tf_score": "NA",

    # Somatic mutations (both pipelines)
    "n_snvs_pass":            "NA",
    "mean_vaf":               "NA",
    "kras_hotspot_detected":  "NA",

    # Transcriptome inference (Pipeline B)
    "pfe_mlh1":               "NA",
    "pfe_cdkn2a":             "NA",
    "n_expressed_inferred":   "NA",
}

# ── Parse fragment summary JSON (available from both pipelines) ───────────
frag_file = "${fragment_json}"
if os.path.exists(frag_file) and frag_file != "null":
    try:
        with open(frag_file) as f:
            frag = json.load(f)
        row["median_fragment_size"]    = frag.get("median_fragment_size", "NA")
        row["sl_ratio_global"]         = frag.get("global_sl_ratio", "NA")
        short = frag.get("short_frags_100_150", 0)
        long_ = frag.get("long_frags_151_220", 0)
        total = frag.get("total_fragments", 1)
        row["pct_short_frags"]  = round(short / total * 100, 2) if total > 0 else "NA"
        row["pct_long_frags"]   = round(long_  / total * 100, 2) if total > 0 else "NA"

        # Motif Diversity Score (Shannon entropy of end motifs if available)
        motifs = frag.get("end_motif_freqs", {})
        if motifs:
            h = -sum(p * math.log2(p) for p in motifs.values() if p > 0)
            row["end_motif_diversity_mds"] = round(h, 4)

        # WPS scores
        wps = frag.get("wps_scores", {})
        row["wps_mlh1_tss"] = wps.get("MLH1", "NA")

        # EPIC-seq PFE
        pfe = frag.get("pfe_scores", {})
        row["pfe_mlh1"]            = pfe.get("MLH1", "NA")
        row["pfe_cdkn2a"]          = pfe.get("CDKN2A", "NA")
        row["n_expressed_inferred"]= frag.get("n_expressed_inferred", "NA")
    except Exception as e:
        print(f"Warning: could not parse fragment JSON: {e}")

# ── Parse ichorCNA params ─────────────────────────────────────────────────
ichorcna_file = "${ichorcna_params}"
if os.path.exists(ichorcna_file) and ichorcna_file != "null":
    try:
        with open(ichorcna_file) as f:
            for line in f:
                line = line.strip()
                if line.startswith("Tumor Fraction"):
                    row["tumor_fraction"] = float(line.split(":")[-1].strip())
                elif line.startswith("Ploidy"):
                    row["ploidy"] = float(line.split(":")[-1].strip())
    except Exception as e:
        print(f"Warning: could not parse ichorCNA params: {e}")

# ── Parse somatic summary TSV ──────────────────────────────────────────────
somatic_file = "${somatic_summary}"
if os.path.exists(somatic_file) and somatic_file != "null":
    try:
        with open(somatic_file) as f:
            rows_s = list(csv.DictReader(f, delimiter='\\t'))
        row["n_snvs_pass"] = len(rows_s)
        vafs = [float(r["vaf"]) for r in rows_s if r.get("vaf", "NA") != "NA"]
        row["mean_vaf"] = round(sum(vafs)/len(vafs), 5) if vafs else "NA"
        kras_chroms = {"chr12"}
        kras_hits = [r for r in rows_s
                     if r.get("chrom") in kras_chroms and
                     int(r.get("pos", 0)) in range(25245340, 25245360)]
        row["kras_hotspot_detected"] = len(kras_hits) > 0
    except Exception as e:
        print(f"Warning: could not parse somatic summary: {e}")

# ── Write output ──────────────────────────────────────────────────────────
out_file = f"{sample_id}_manifest_row.tsv"
with open(out_file, "w", newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter='\\t')
    w.writeheader()
    w.writerow(row)

print(f"Manifest row written for {sample_id} (pipeline={pipeline}, assay={assay_type})")
print(f"  tumor_fraction={row['tumor_fraction']}, median_frag={row['median_fragment_size']}")
PYEOF
    """
}
