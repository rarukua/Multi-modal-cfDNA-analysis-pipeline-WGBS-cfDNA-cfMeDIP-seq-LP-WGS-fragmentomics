# Multi-Modal cfDNA Analysis Pipeline

> **Portfolio project** | Independent analysis using public datasets (TCGA, EGA, GEO)
> Assays: WGBS-cfDNA · cfMeDIP-seq · LP-WGS cfDNA (fragmentomics)

---

## Conceptual Framework

A single cfDNA fragment in plasma is simultaneously a record of the **genomic, epigenomic,
transcriptomic, and chromatin state** of its cell of origin. Each characteristic is readable
from sequencing data but requires a different assay and different upstream processing:

```
                    ┌──────────────────────────────────────────────────┐
                    │         cfDNA fragment in plasma                  │
                    │                                                    │
                    │  SIZE ──────► fragment length (nucleosome state)  │
                    │  POSITION ──► preferred ends (chromatin access)   │
                    │  COVERAGE ──► CNV / promoter expression           │
                    │  METHYLATION► CpG state (tissue-of-origin, CIMP)  │
                    │  MUTATION ──► somatic SNVs (ctDNA)                │
                    │  STRUCTURE ──► SVs, CNVs (genomic instability)    │
                    └──────────────────────────────────────────────────┘
                                         │
              ┌──────────────────────────┼────────────────────────────┐
              │                          │                             │
     WGBS-cfDNA / cfMeDIP         LP-WGS cfDNA               Panel sequencing
     (bisulfite-treated)          (no bisulfite)              (targeted regions)
              │                          │                             │
    Pipeline A (this repo)      Pipeline B (this repo)        [future work]
```

**Key architectural decision:** Methylation and fragmentomics use different upstream paths
because bisulfite treatment fundamentally changes what you can measure. They share a
**Unified Output Schema** so the downstream R analysis can integrate both.

---

## The 6 cfDNA Signals and How Methylation Interacts

| Signal | Assay | How methylation interacts |
|--------|-------|--------------------------|
| **Fragment size** | LP-WGS, WGBS | Hypermethylated (silenced) loci have stable nucleosomes → regular ~167bp fragments. Active/hypomethylated loci release shorter fragments |
| **Fragment position / preferred ends** | LP-WGS, WGBS | Nuclease cleavage sites are determined by nucleosome positioning, which is shaped by methylation state |
| **Coverage / CNV** | LP-WGS | Methylated CpG island promoters are enriched in cfMeDIP; coverage depth encodes both CNV and methylation state |
| **DNA methylation** | WGBS-cfDNA, cfMeDIP | Direct measurement; tissue-of-origin, CIMP, gene silencing |
| **Somatic mutations** | WGBS, Panel | In bisulfite-treated reads, true C→T mutations must be distinguished from bisulfite conversion — only possible with methylation co-observation on same read |
| **Chromatin state / nucleosome** | LP-WGS (Griffin/WPS) | WPS and nucleosome profiles are surrogates for chromatin accessibility; methylation is the epigenetic mechanism underlying that accessibility |
| **Transcriptome inference** | LP-WGS (EPIC-seq) | Promoter coverage in cfDNA reflects nucleosome occupancy at TSS; correlates with gene expression because methylation-driven silencing depletes promoter coverage |

---

## Repository Structure

```
cfdna-multimodal-pipeline/
│
├── README.md
├── PIPELINE_A.md                      ← WGBS-cfDNA / cfMeDIP methods
├── PIPELINE_B.md                      ← LP-WGS fragmentomics methods
│
│── pipeline_A_methylation/            ◄ PRIMARY: bisulfite-based cfDNA
│   ├── main_A.nf                      Nextflow entry for Pipeline A
│   ├── workflows/
│   │   ├── wgbs_cfdna.nf             WGBS-cfDNA: bisulfite align → CpG calls
│   │   └── cfmedip.nf                cfMeDIP-seq: enrichment → coverage
│   └── modules/
│       ├── bismark_align.nf           (bisulfite-aware)
│       ├── bismark_extract.nf
│       ├── medestrand.nf             cfMeDIP methylation quantification
│       ├── mutect2_cfDNA.nf          somatic SNV calling (bisulfite-aware)
│       └── methyldackel.nf           alternative CpG extractor
│
├── pipeline_B_fragmentomics/          ◄ PRIMARY: LP-WGS cfDNA
│   ├── main_B.nf                      Nextflow entry for Pipeline B
│   ├── workflows/
│   │   └── lpwgs_fragmentomics.nf    align → all 6 fragmentomic features
│   └── modules/
│       ├── bwa_mem2_align.nf          (standard WGS alignment)
│       ├── fragment_features.nf       size, ends, DELFI, WPS
│       ├── ichorcna.nf               CNV + tumor fraction
│       ├── griffin.nf                nucleosome profiling
│       ├── epicseq.nf                promoter coverage → expression
│       └── mutect2_lpwgs.nf          somatic SNVs (non-bisulfite)
│
├── shared/                            ◄ Used by BOTH pipelines
│   ├── schema/
│   │   └── unified_manifest.schema.json   Output contract between pipelines
│   ├── modules/
│   │   ├── fastqc.nf
│   │   ├── trim_galore.nf
│   │   ├── multiqc.nf
│   │   └── emit_unified_manifest.nf  Writes unified TSV for downstream
│   └── conf/
│       ├── base.config
│       └── containers.config
│
├── downstream/                        ◄ R MARKDOWN (not Nextflow)
│   ├── R/
│   │   ├── 00_load_unified_manifest.R     Parse unified schema outputs
│   │   ├── 01_methylation_analysis.R      DMRs, CIMP, tissue-of-origin
│   │   ├── 02_fragmentomics_analysis.R    Fragment length, DELFI, WPS
│   │   ├── 03_cnv_tumor_fraction.R        ichorCNA results, ctDNA tracking
│   │   ├── 04_somatic_mutations.R         Variant filtering, VAF, clonality
│   │   ├── 05_transcriptome_inference.R   EPIC-seq promoter coverage → expr
│   │   └── 06_multimodal_integration.R    Joint analysis across all signals
│   └── notebooks/
│       ├── Pipeline_A_Report.Rmd
│       ├── Pipeline_B_Report.Rmd
│       └── Multimodal_Integration_Report.Rmd
│
├── docs/
│   ├── architecture.md
│   ├── tool_rationale.md
│   ├── methylation_fragmentomics_interaction.md
│   └── unified_schema_spec.md
│
└── samplesheets/
    ├── pipeline_A_samples.csv
    └── pipeline_B_samples.csv
```

---

## Unified Output Schema

Both pipelines emit a `cfDNA_unified_manifest.tsv` with one row per sample.
This is the contract that allows downstream R to work with outputs from either pipeline.

```
sample_id | assay_type | tumor_fraction | methylation_cov | frag_median |
sl_ratio_variance | top_dmr_count | somatic_snv_count | wps_mlh1 | ...
```

See `shared/schema/unified_manifest.schema.json` for full spec.

---

## Datasets Used

| Pipeline | Dataset | Accession | Description |
|----------|---------|-----------|-------------|
| A (WGBS-cfDNA) | Kang et al. 2022 | GEO GSE184643 | WGBS of plasma cfDNA, CRC vs healthy |
| A (cfMeDIP) | Shen et al. 2018 | GEO GSE113740 | cfMeDIP-seq, multiple cancer types |
| B (LP-WGS) | Cristiano et al. 2019 | EGA EGAD00001005339 | DELFI — 208 cancer, 215 healthy |
| B (LP-WGS) | Snyder et al. 2016 | GEO GSE71378 | WPS nucleosome reference dataset |

---

## Quickstart

```bash
# Pipeline A — WGBS-cfDNA or cfMeDIP
nextflow run pipeline_A_methylation/main_A.nf \
  --assay wgbs_cfdna \
  --input samplesheets/pipeline_A_samples.csv \
  --genome hg38 \
  --outdir results/pipeline_A \
  -profile docker

# Pipeline B — LP-WGS fragmentomics
nextflow run pipeline_B_fragmentomics/main_B.nf \
  --input samplesheets/pipeline_B_samples.csv \
  --genome hg38 \
  --outdir results/pipeline_B \
  -profile docker

# Downstream integration (after both pipelines complete)
Rscript -e "rmarkdown::render('downstream/notebooks/Multimodal_Integration_Report.Rmd')"
```

---

## References

1. Cristiano S et al. (2019) DELFI. *Nature* 570:385 — Fragment size ratios for cancer detection
2. Snyder MW et al. (2016) WPS. *Cell* 164:57 — Nucleosome footprinting from cfDNA
3. Doebley AL et al. (2022) Griffin. *Nat Commun* 13:7475 — Nucleosome profiling
4. Adalsteinsson VA et al. (2017) ichorCNA. *Nat Commun* 8:1324 — Tumor fraction
5. Shen SY et al. (2018) cfMeDIP-seq. *Nature* 563:579 — Methylation enrichment
6. Jiang P et al. (2020) EPIC-seq. *Nat Biotechnol* — Transcriptome from cfDNA
7. Kang S et al. (2022) WGBS-cfDNA CRC. *Nat Commun* — CRC methylation liquid biopsy
8. NIH/NIGMS WGBS Module (P20GM103466) — https://github.com/NIGMS/DNA-Methylation-Sequencing-Analysis-with-WGBS
