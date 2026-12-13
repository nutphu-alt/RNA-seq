#!/usr/bin/env Rscript
# Differential expression for ONE contrast (RNA_seq pipeline, added 2026-12-11).
#
# From the author's earlier R scripts:
#   (4)  DE genes analysis.R   results(), p-value histograms, DE table (padj filter, sorted by log2FC)
#   (5)  Volcano plot.R        lfcShrink(type = "apeglm") + EnhancedVolcano
#   (7)  heatmap v1            log2 normalised counts of DE genes, no clustering, no scaling
#   (8)  heatmap v2            row z-scores
#   (9)  heatmap v3            row z-scores, genes and samples clustered
#   (10) heatmap v4            only the contrast's samples, annotated, clustered; + strong-fold-change genes
#   (12) MA plot.R             plotMA, unshrunken and shrunken
# Changes: the model comes from deseq2_qc (dds.rds, DESeq() run once); the contrast and what counts as
# significant are parameters (padj cutoff, |log2FC| cutoff, which log2FC -- apeglm-shrunken or not -- and
# whether DESeq2 tests against the log2FC cutoff); ONE log2FC (log2FC_used) decides significance for the
# tables, volcano, heatmaps and enrichment, so they agree (the scripts used the raw log2FC for the table
# and the shrunken one for the volcano); mor_normalization() is not needed (= DESeq2's median-of-ratios
# normalised counts); genes are labelled with gene names and carry their gene type (gene_biotype).
# v2 and v3 are kept as files because v4 differs from them only in which samples are shown.
#
# usage: deseq2_de.R --dds dds.rds --annotation gene_annotation.tsv --id 4T1_vs_B16 --variable condition
#                    --reference B16 --target 4T1 --padj 0.01 --lfc 1 --lfc_type shrunken --lfc_test false
#                    --high_lfc 4 --n_labels 30   (n_labels = labelled genes PER direction)

.f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))[1]
source(file.path(dirname(normalizePath(.f)), "rnaseq_helpers.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(EnhancedVolcano)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(RColorBrewer)
})

opt <- parse_args(c("dds", "annotation", "id", "variable", "reference", "target"))
alpha    <- as.numeric(if (is.null(opt$padj)) 0.01 else opt$padj)
lfc_cut  <- as.numeric(if (is.null(opt$lfc)) 1 else opt$lfc)
high_lfc <- as.numeric(if (is.null(opt$high_lfc)) 4 else opt$high_lfc)
n_labels <- as.integer(if (is.null(opt$n_labels)) 30 else opt$n_labels)
lfc_type <- if (is.null(opt$lfc_type)) "shrunken" else opt$lfc_type
lfc_test <- tolower(if (is.null(opt$lfc_test)) "false" else opt$lfc_test) == "true"
if (!lfc_type %in% c("shrunken", "unshrunken")) stop("--lfc_type must be shrunken or unshrunken (got '", lfc_type, "')")
id <- opt$id; v <- opt$variable
ref <- safe_level(opt$reference); tgt <- safe_level(opt$target)

dds <- readRDS(opt$dds)
ann <- read.delim(opt$annotation, colClasses = "character", quote = "")
if (!"gene_biotype" %in% colnames(ann)) ann$gene_biotype <- "unknown"
gene_name    <- function(ids) { n <- ann$gene_name[match(ids, ann$gene_id)];    ifelse(is.na(n), ids, n) }
gene_biotype <- function(ids) { b <- ann$gene_biotype[match(ids, ann$gene_id)]; ifelse(is.na(b), "unknown", b) }

if (!v %in% colnames(colData(dds))) stop("variable '", v, "' is not in the design")
lv <- levels(dds[[v]])
for (x in c(ref, tgt)) if (!x %in% lv) stop("level '", x, "' not in ", v, " (levels: ", paste(lv, collapse = ", "), ")")

# Reference level first, then re-fit the Wald test so the target-vs-reference coefficient exists
# (needed by lfcShrink(type = "apeglm"), which shrinks a coefficient, not a contrast).
# Dispersions are kept from deseq2_qc.
dds[[v]] <- relevel(dds[[v]], ref = ref)
dds <- nbinomWaldTest(dds, quiet = TRUE)
coef_name <- paste0(v, "_", tgt, "_vs_", ref)
if (!coef_name %in% resultsNames(dds)) stop("coefficient ", coef_name, " not found; have: ", paste(resultsNames(dds), collapse = ", "))

# --- the test (params.de_lfc_test) ----------------------------------------------------------------
#   false: H0 log2FC = 0 ("did the gene change at all?"); the |log2FC| cutoff is applied afterwards
#   true : H0 |log2FC| <= de_lfc ("did it change by MORE than the cutoff?"); stricter, padj answers that
res <- if (lfc_test) {
  results(dds, contrast = c(v, tgt, ref), alpha = alpha, lfcThreshold = lfc_cut, altHypothesis = "greaterAbs")
} else {
  results(dds, contrast = c(v, tgt, ref), alpha = alpha)
}
# apeglm-shrunken log2FC; with res given, lfcShrink keeps res's p-values and padj
resLFC <- lfcShrink(dds = dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

settings <- sprintf("padj < %g, |log2FC| >= %g, log2FC = %s, test = %s", alpha, lfc_cut, lfc_type,
                    if (lfc_test) sprintf("|log2FC| > %g (lfcThreshold)", lfc_cut) else "log2FC != 0")
writeLines(c(paste("settings:", settings), capture.output(summary(res, alpha = alpha))),
           paste0(id, "_results_summary.txt"))

# --- samples of this contrast and their normalised counts --------------------------------------
in_contrast <- as.character(dds[[v]]) %in% c(ref, tgt)
samples <- colnames(dds)[in_contrast]
norm <- counts(dds, normalized = TRUE)[, samples, drop = FALSE]

# --- tables (script 4) ----------------------------------------------------------------------------
# ONE log2FC decides "significant" everywhere (2026-12-11): log2FC_used (params.de_lfc_type) drives the
# direction column, the volcano (x-axis and colours), the heatmaps and -- through the direction column --
# the enrichment gene sets, so they cannot disagree. Both raw and shrunken values are kept in the table.
tab <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  mutate(gene_name    = gene_name(gene_id),
         gene_biotype = gene_biotype(gene_id),
         log2FoldChange_shrunk = resLFC$log2FoldChange[match(gene_id, rownames(resLFC))],
         log2FC_used  = if (lfc_type == "shrunken") log2FoldChange_shrunk else log2FoldChange,
         direction = case_when(!is.na(padj) & padj < alpha & log2FC_used >=  lfc_cut ~ "up",
                               !is.na(padj) & padj < alpha & log2FC_used <= -lfc_cut ~ "down",
                               TRUE ~ "ns")) %>%
  relocate(gene_name, gene_biotype, .after = gene_id) %>%
  bind_cols(as.data.frame(norm) %>% rename_with(~ paste0("norm_", .x)))
tab <- tab %>% arrange(desc(log2FC_used), desc(padj))
sig <- tab %>% filter(direction != "ns")
write_tsv(tab, paste0(id, "_de_all_genes.tsv"))
write_tsv(sig, paste0(id, "_de_significant.tsv"))
counts_line <- sprintf("%s: %d genes tested, %d significant (%s): %d up in %s, %d down",
                       id, sum(!is.na(tab$padj)), nrow(sig), settings,
                       sum(sig$direction == "up"), opt$target, sum(sig$direction == "down"))
message(counts_line)
writeLines(counts_line, paste0(id, "_de_counts.txt"))

# --- p-value histograms (script 4) -------------------------------------------------------------------
save_plot(paste0(id, "_pvalue_histograms"), function() {
  par(mfrow = c(1, 2))
  hist(res$padj,   col = "lightblue", main = "Adjusted p-value distribution", xlab = "padj")
  hist(res$pvalue, col = "grey",      main = "Non-adjusted p-value distribution", xlab = "pvalue")
}, 10, 4.5)

# --- volcano (script 5) -------------------------------------------------------------------------------
# Built from the table itself: x = log2FC_used, y = padj, and the point colours come from the table's
# classification (colCustom), so a gene is red on the plot exactly when it is up / down in the table.
#  - padj can underflow to exactly 0 for very strong genes (likely for two different cell lines); those are
#    drawn at 0.1 x the smallest non-zero padj (EnhancedVolcano's own rule) and counted in the summary;
#  - the volcano_labels most significant UP genes and as many DOWN genes are labelled (0 = no labels).
vol <- tab %>% filter(!is.na(padj), !is.na(log2FC_used))
n_zero <- sum(vol$padj == 0)
if (n_zero > 0) {
  floor_p <- 0.1 * min(vol$padj[vol$padj > 0])
  vol$padj[vol$padj == 0] <- floor_p
  cat(sprintf("volcano: %d gene(s) with padj = 0 drawn at padj = %.3g\n", n_zero, floor_p),
      file = paste0(id, "_results_summary.txt"), append = TRUE)
}
xmax <- max(2, ceiling(max(abs(vol$log2FC_used))))
ymax <- max(2, ceiling(max(-log10(vol$padj))) + 1)
rank_lab <- function(d) d$gene_name[order(d$padj, -abs(d$log2FC_used))]
top_up   <- head(rank_lab(vol[vol$direction == "up", ]),   n_labels)
top_down <- head(rank_lab(vol[vol$direction == "down", ]), n_labels)
top_lab  <- c(top_up, top_down)

cls <- case_when(vol$direction == "up"   ~ "Significant: up",
                 vol$direction == "down" ~ "Significant: down",
                 vol$padj < alpha        ~ "padj only",
                 abs(vol$log2FC_used) >= lfc_cut ~ "log2FC only",
                 TRUE                    ~ "Not significant")
pal <- c("Not significant" = "grey60", "log2FC only" = "#1B9E77", "padj only" = "#7570B3",
         "Significant: up" = "#D95F02", "Significant: down" = "#2166AC")
keyvals <- pal[cls]
names(keyvals) <- cls

set.seed(1)                                                     # label placement (ggrepel) is random
p_vol <- EnhancedVolcano(vol, x = "log2FC_used", y = "padj", lab = vol$gene_name,
                         selectLab = if (length(top_lab)) top_lab else "",
                         drawConnectors = TRUE, max.overlaps = Inf, labSize = 3.2,
                         xlim = c(-xmax, xmax), ylim = c(0, ymax),
                         pCutoff = alpha, FCcutoff = lfc_cut, pointSize = 2.0, colCustom = keyvals,
                         xlab = bquote(~Log[2] ~ "fold change (" * .(lfc_type) * ")"),
                         ylab = bquote(~-Log[10] ~ italic(padj)),
                         title = sprintf("%s versus %s", opt$target, opt$reference),
                         subtitle = sprintf("%s; %d up, %d down; top %d up + %d down labelled",
                                            settings, sum(vol$direction == "up"), sum(vol$direction == "down"),
                                            length(top_up), length(top_down)),
                         caption = sprintf("%d genes tested", nrow(vol)))
save_plot(paste0(id, "_volcano"), function() print(p_vol), 12, 9)

# --- MA plots (script 12) ------------------------------------------------------------------------------
save_plot(paste0(id, "_MA_plot"), function() {
  par(mfrow = c(1, 2))
  plotMA(res, alpha = alpha, main = "MA plot (unshrunken)")
  plotMA(resLFC, alpha = alpha, main = "MA plot (apeglm-shrunken)")
}, 11, 5)

# --- heatmaps (scripts 7-10) -----------------------------------------------------------------------------
ann_col <- data.frame(row.names = samples, check.names = FALSE)
for (cv in grep("_label$", colnames(colData(dds)), value = TRUE)) {
  ann_col[[sub("_label$", "", cv)]] <- as.character(colData(dds)[samples, cv])
}
ann_cols <- annotation_palette(ann_col)
show_names <- function(n) n <= 60
heat_matrix <- function(ids) {
  m <- norm[ids, , drop = FALSE]
  rownames(m) <- make.unique(gene_name(ids))
  m
}
zscore <- function(m) {
  m <- m[apply(m, 1, sd) > 0, , drop = FALSE]
  t(scale(t(m)))
}

if (nrow(sig) >= 2) {
  m_sig <- heat_matrix(sig$gene_id)

  # v1: log2 normalised counts, unscaled, not clustered (script 7)
  save_plot(paste0(id, "_heatmap_v1_log2_unscaled"), function() {
    pheatmap(log2(m_sig + 1), cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
             show_rownames = show_names(nrow(m_sig)), show_colnames = TRUE,
             annotation_col = ann_col, annotation_colors = ann_cols,
             main = sprintf("%s: %d DE genes, log2(normalised counts + 1)", id, nrow(m_sig)))
  }, 7, 8)
  save_plot(paste0(id, "_DE_log2_counts_histogram"), function() {
    hist(log2(as.vector(m_sig) + 1), col = "dodgerblue", main = "log2(normalised counts + 1) of DE genes", xlab = "log2(count + 1)")
  }, 6, 4.5)

  z <- zscore(m_sig)
  # z-score sanity check (script 8): row means should sit at zero
  save_plot(paste0(id, "_zscore_row_means_histogram"), function() {
    hist(rowMeans(z), main = "Row means of z-scores", xlab = "Z-score values", col = "dodgerblue2")
  }, 6, 4.5)

  # v2: z-scores, not clustered (script 8)
  save_plot(paste0(id, "_heatmap_v2_zscore"), function() {
    pheatmap(z, cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
             show_rownames = show_names(nrow(z)), show_colnames = TRUE,
             annotation_col = ann_col, annotation_colors = ann_cols,
             main = sprintf("%s: DE genes, row z-scores", id))
  }, 7, 8)

  # v3/v4: z-scores, genes and samples clustered, annotated (scripts 9-10)
  if (nrow(z) >= 2) {
    save_plot(paste0(id, "_heatmap_v4_zscore_clustered"), function() {
      pheatmap(z, cluster_rows = TRUE, cluster_cols = ncol(z) >= 2,
               show_rownames = show_names(nrow(z)), show_colnames = TRUE,
               annotation_col = ann_col, annotation_colors = ann_cols,
               main = sprintf("%s: DE genes, row z-scores, clustered", id))
    }, 7, 8)
  }

  # strong fold change only (script 10; the script kept log2FC > 4 -- here both directions)
  strong <- sig %>% filter(abs(log2FC_used) > high_lfc)
  if (nrow(strong) >= 2) {
    zs <- zscore(heat_matrix(strong$gene_id))
    if (nrow(zs) >= 2) {
      save_plot(paste0(id, "_heatmap_high_fold_change"), function() {
        pheatmap(zs, cluster_rows = TRUE, cluster_cols = ncol(zs) >= 2, clustering_method = "average",
                 show_rownames = show_names(nrow(zs)), show_colnames = TRUE,
                 annotation_col = ann_col, annotation_colors = ann_cols,
                 main = sprintf("%s: |log2FC| > %g (%d genes), clustered", id, high_lfc, nrow(zs)))
      }, 7, 8)
    }
  } else {
    message(sprintf("fewer than 2 genes with |log2FC| > %g: high-fold-change heatmap skipped", high_lfc))
  }
} else {
  message("fewer than 2 significant genes: heatmaps skipped")
}

writeLines(capture.output(sessionInfo()), paste0(id, "_sessionInfo.txt"))
