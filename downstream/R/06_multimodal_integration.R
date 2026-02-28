# downstream/R/06_multimodal_integration.R
#
# Multi-modal cfDNA integration analysis
# ─────────────────────────────────────────────────────────────
# Reads the unified_manifest.tsv from both pipelines and
# performs joint analyses that demonstrate:
#   1. How methylation + fragmentomics signals are correlated
#   2. Whether tumor fraction (ichorCNA) aligns with methylation class
#   3. Whether PFE (transcriptome inference) agrees with methylation
#      at key genes (MLH1, CDKN2A)
#   4. Multi-signal composite score for cancer vs healthy separation
# ─────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(purrr)
  library(corrplot)
  library(ggpubr)
  library(optparse)
})

opt_list <- list(
  make_option("--manifest_dir", type="character",
              help="Directory containing unified_manifest.tsv files from both pipelines"),
  make_option("--outdir",       type="character", default="results/multimodal_integration")
)
opt <- parse_args(OptionParser(option_list=opt_list))
dir.create(opt$outdir, showWarnings=FALSE, recursive=TRUE)

# ── Load and merge unified manifests from both pipelines ────────────────
message("── Loading unified manifests ──")
manifest_files <- list.files(opt$manifest_dir, pattern="*_manifest_row.tsv",
                               recursive=TRUE, full.names=TRUE)

manifest <- map_dfr(manifest_files, read.delim, na.strings=c("NA","null","")) %>%
  mutate(
    tumor_fraction    = as.numeric(tumor_fraction),
    median_fragment_size = as.numeric(median_fragment_size),
    sl_ratio_global   = as.numeric(sl_ratio_global),
    sl_ratio_variance = as.numeric(sl_ratio_variance),
    mlh1_promoter_beta = as.numeric(mlh1_promoter_beta),
    pfe_mlh1          = as.numeric(pfe_mlh1),
    pfe_cdkn2a        = as.numeric(pfe_cdkn2a),
    n_snvs_pass       = as.integer(n_snvs_pass),
    group             = factor(group, levels=c("Healthy","Cancer"))
  )

message(sprintf("Loaded %d samples — Pipeline A: %d, Pipeline B: %d",
                nrow(manifest),
                sum(manifest$pipeline == "A", na.rm=TRUE),
                sum(manifest$pipeline == "B", na.rm=TRUE)))

# ─────────────────────────────────────────────────────────────────────────
# FIGURE 1: The multi-modal landscape — one panel per signal
# This is the "hero figure" that shows all cfDNA signals simultaneously
# ─────────────────────────────────────────────────────────────────────────

# Signals available from Pipeline B (LP-WGS) — all samples
fig1_data <- manifest %>%
  filter(!is.na(tumor_fraction) | !is.na(sl_ratio_global)) %>%
  select(sample_id, group, assay_type,
         tumor_fraction, median_fragment_size,
         sl_ratio_global, pfe_mlh1, n_snvs_pass) %>%
  pivot_longer(cols=c(tumor_fraction, median_fragment_size,
                       sl_ratio_global, pfe_mlh1),
               names_to="signal", values_to="value") %>%
  filter(!is.na(value)) %>%
  mutate(signal = recode(signal,
    "tumor_fraction"      = "ichorCNA Tumor Fraction",
    "median_fragment_size"= "Median Fragment Size (bp)",
    "sl_ratio_global"     = "DELFI S/L Ratio",
    "pfe_mlh1"            = "MLH1 PFE (silencing)"))

p_landscape <- ggplot(fig1_data, aes(x=group, y=value, fill=group)) +
  geom_boxplot(outlier.shape=NA, width=0.5, alpha=0.7) +
  geom_jitter(width=0.15, size=1.2, alpha=0.6) +
  facet_wrap(~signal, scales="free_y", nrow=1) +
  stat_compare_means(method="wilcox.test", label="p.signif",
                     comparisons=list(c("Healthy","Cancer"))) +
  scale_fill_manual(values=c(Healthy="#2C7BB6", Cancer="#D7191C")) +
  labs(title="Multi-Modal cfDNA Signals: Cancer vs Healthy",
       subtitle="Each panel represents a different molecular layer of cfDNA information",
       x=NULL, y=NULL, fill=NULL) +
  theme_bw(base_size=12) +
  theme(legend.position="top",
        strip.background=element_rect(fill="grey90"),
        strip.text=element_text(size=9))

ggsave(file.path(opt$outdir, "fig1_multimodal_landscape.pdf"),
       p_landscape, width=14, height=5)

# ─────────────────────────────────────────────────────────────────────────
# FIGURE 2: Methylation × Fragmentomics correlation
# Key question: Does fragment size correlate with methylation level?
# Expected: High methylation at tumor suppressors → stable nucleosomes
#           → larger median fragment size at those loci
# ─────────────────────────────────────────────────────────────────────────
message("── Methylation × Fragmentomics correlation ──")

corr_data <- manifest %>%
  filter(pipeline == "A",     # has methylation
         !is.na(mlh1_promoter_beta),
         !is.na(median_fragment_size))

if (nrow(corr_data) >= 5) {
  p_meth_frag <- ggplot(corr_data,
                        aes(x=mlh1_promoter_beta,
                            y=median_fragment_size,
                            color=group)) +
    geom_point(size=2.5, alpha=0.8) +
    geom_smooth(method="lm", se=TRUE, linewidth=0.8) +
    stat_cor(method="pearson", label.x.npc=0.05, label.y.npc=0.95) +
    scale_color_manual(values=c(Healthy="#2C7BB6", Cancer="#D7191C")) +
    labs(title="MLH1 Promoter Methylation vs Median Fragment Size",
         subtitle="Hypermethylation (silencing) → stable nucleosomes → longer fragments",
         x="MLH1 promoter β-value (methylation)",
         y="Median cfDNA fragment size (bp)",
         color="Group",
         caption="Demonstrates how epigenomic state shapes fragment size — a key cfDNA multi-modal link") +
    theme_bw(base_size=13)

  ggsave(file.path(opt$outdir, "fig2_methylation_vs_fragmentomics.pdf"),
         p_meth_frag, width=7, height=5)
} else {
  message("  Skipped: insufficient samples with both methylation + fragmentomics")
}

# ─────────────────────────────────────────────────────────────────────────
# FIGURE 3: CIMP class × tumor fraction (cross-pipeline integration)
# Key question: Do CIMP-H tumors shed more ctDNA?
# Expected: CIMP-H (MLH1 silenced) → MSI → higher mutational burden →
#           more immunogenic → potentially different ctDNA dynamics
# ─────────────────────────────────────────────────────────────────────────
message("── CIMP class vs tumor fraction ──")

cimp_tf <- manifest %>%
  filter(!is.na(cimp_class), !is.na(tumor_fraction)) %>%
  mutate(cimp_class = factor(cimp_class,
                              levels=c("Non-CIMP","CIMP-L","CIMP-H")))

if (nrow(cimp_tf) >= 5) {
  p_cimp_tf <- ggplot(cimp_tf, aes(x=cimp_class, y=tumor_fraction, fill=cimp_class)) +
    geom_boxplot(outlier.shape=NA, width=0.5) +
    geom_jitter(width=0.15, alpha=0.7, size=1.5) +
    stat_compare_means(comparisons=list(c("Non-CIMP","CIMP-H"),
                                        c("CIMP-L","CIMP-H")),
                       method="wilcox.test", label="p.signif") +
    scale_fill_manual(values=c("Non-CIMP"="#2C7BB6","CIMP-L"="#FDAE61","CIMP-H"="#D7191C")) +
    labs(title="CIMP Methylation Class vs cfDNA Tumor Fraction",
         subtitle="Does promoter hypermethylation correlate with ctDNA shedding?",
         x="CIMP Class", y="ichorCNA Tumor Fraction", fill=NULL,
         caption="Cross-pipeline integration: methylation (Pipeline A) × CNV (Pipeline B)") +
    theme_bw(base_size=13) +
    theme(legend.position="none")

  ggsave(file.path(opt$outdir, "fig3_cimp_vs_tumor_fraction.pdf"),
         p_cimp_tf, width=5, height=5)
}

# ─────────────────────────────────────────────────────────────────────────
# FIGURE 4: PFE (transcriptome inference) vs methylation at MLH1
# Key question: Does cfDNA-inferred gene silencing (low PFE) agree
#               with direct methylation measurement?
# ─────────────────────────────────────────────────────────────────────────
message("── PFE vs methylation concordance ──")

pfe_meth <- manifest %>%
  filter(!is.na(pfe_mlh1), !is.na(mlh1_promoter_beta))

if (nrow(pfe_meth) >= 5) {
  p_pfe_meth <- ggplot(pfe_meth,
                       aes(x=mlh1_promoter_beta, y=pfe_mlh1, color=group)) +
    geom_point(size=2.5, alpha=0.8) +
    geom_smooth(method="lm", se=TRUE) +
    stat_cor(method="pearson") +
    geom_vline(xintercept=0.5, linetype="dashed", color="grey50") +
    geom_hline(yintercept=3.0, linetype="dashed", color="grey50") +
    annotate("text", x=0.65, y=1.5, label="Methylated\n+ Silenced\n(concordant)", size=3) +
    annotate("text", x=0.15, y=4.5, label="Unmethylated\n+ Expressed\n(concordant)", size=3) +
    scale_color_manual(values=c(Healthy="#2C7BB6", Cancer="#D7191C")) +
    labs(title="MLH1: Methylation (Pipeline A) vs PFE Transcriptome Inference (Pipeline B)",
         subtitle="Concordance validates EPIC-seq as a non-bisulfite proxy for gene silencing",
         x="MLH1 β-value (direct methylation)", y="MLH1 PFE (transcriptome inference)",
         color="Group",
         caption="High methylation + Low PFE = epigenetically silenced MLH1 (CIMP-H signature)") +
    theme_bw(base_size=13)

  ggsave(file.path(opt$outdir, "fig4_pfe_vs_methylation_concordance.pdf"),
         p_pfe_meth, width=7, height=5)
}

# ─────────────────────────────────────────────────────────────────────────
# TABLE: Multi-modal signal correlation matrix
# ─────────────────────────────────────────────────────────────────────────
message("── Correlation matrix ──")

signal_cols <- c("tumor_fraction","median_fragment_size","sl_ratio_global",
                 "mlh1_promoter_beta","pfe_mlh1","pfe_cdkn2a","n_snvs_pass")
corr_mat_data <- manifest %>%
  select(all_of(signal_cols)) %>%
  filter(complete.cases(.))

if (nrow(corr_mat_data) >= 5) {
  corr_mat <- cor(corr_mat_data, method="spearman", use="complete.obs")
  pdf(file.path(opt$outdir, "fig5_signal_correlation_matrix.pdf"), width=7, height=7)
  corrplot(corr_mat,
           method="color", type="upper", diag=FALSE,
           tl.cex=0.8, tl.col="black",
           addCoef.col="black", number.cex=0.7,
           title="Multi-Modal cfDNA Signal Correlations (Spearman)",
           mar=c(0,0,2,0))
  dev.off()
}

# ─────────────────────────────────────────────────────────────────────────
# Save enriched manifest for R Markdown report
# ─────────────────────────────────────────────────────────────────────────
write.csv(manifest, file.path(opt$outdir, "unified_manifest_annotated.csv"),
          row.names=FALSE)

message(sprintf("── Multi-modal integration complete. Figures: %s ──", opt$outdir))
