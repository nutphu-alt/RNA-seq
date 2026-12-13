#!/usr/bin/env Rscript
# DESeq2 model + sample-level QC (RNA_seq pipeline, added 2026-12-11).
#
# From the author's earlier R scripts:
#   (1) DESeq2.R               mean-SD plots before / after variance stabilisation, PCA (mypca), scree plot
#   (2) PCA plot.R             PC1 vs PC2 coloured by condition
#   (3) Count normalization.R  size factors, raw vs normalised box plots
#   (6) Heatmap of DE genes.R  raw vs normalised violin plot (mor_normalization() = DESeq2's own
#                              median-of-ratios size factors, so DESeq2's normalised counts are used)
#   (11) Sample distances.R    sample-to-sample distance heatmap, plotPCA-style PCA (top 500 genes)
# PCA score plots: PC1-PC2, PC1-PC3 and PC2-PC3 for both PCAs (added 2026-12-11).
# Changes: counts come from Salmon via tximport (DESeqDataSetFromTximport), not featureCounts;
# the design is a parameter; all figures and tables are written to files; the fitted model
# (DESeq() run ONCE) is saved for the per-contrast DE step and the cluster analysis.
#
# usage: deseq2_qc.R --txi txi.rds --samplesheet samplesheet.csv --annotation gene_annotation.tsv
#                    --design "~ condition" --min_count 10 --min_samples 0
#   min_count / min_samples  keep genes with >= min_count reads in >= min_samples samples
#                            (min_samples 0 = the size of the smallest group of the last design variable)

.f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))[1]
source(file.path(dirname(normalizePath(.f)), "rnaseq_helpers.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(RColorBrewer)
})

opt <- parse_args(c("txi", "samplesheet", "annotation", "design"))
min_count   <- as.numeric(if (is.null(opt$min_count)) 10 else opt$min_count)
min_samples <- as.integer(if (is.null(opt$min_samples)) 0 else opt$min_samples)

txi <- readRDS(opt$txi)
ss  <- read_samplesheet(opt$samplesheet)
ann <- read.delim(opt$annotation, colClasses = "character", quote = "")
vars <- design_vars(opt$design)

miss <- setdiff(vars, colnames(ss))
if (length(miss)) stop("design variable(s) not in the sample sheet: ", paste(miss, collapse = ", "))
stopifnot(identical(colnames(txi$counts), ss$sample))

# colData: design variables as factors with syntactic levels; original labels kept in <var>_label
coldata <- data.frame(sample = ss$sample, row.names = ss$sample, check.names = FALSE, stringsAsFactors = FALSE)
for (v in vars) {
  # two labels that become the same R name (e.g. "B16-F10" and "B16.F10") would silently merge (2026-12-13)
  lab <- unique(data.frame(label = ss[[v]], level = safe_level(ss[[v]]), stringsAsFactors = FALSE))
  clash <- unique(lab$level[duplicated(lab$level)])
  if (length(clash)) stop("values of '", v, "' become the same R name: ",
                          paste(lab$label[lab$level %in% clash], collapse = " / "), " -- rename them in the sample sheet")
  coldata[[paste0(v, "_label")]] <- ss[[v]]
  coldata[[v]] <- factor(safe_level(ss[[v]]), levels = unique(safe_level(ss[[v]])))
}
level_map <- do.call(rbind, lapply(vars, function(v)
  unique(data.frame(variable = v, label = ss[[v]], level = safe_level(ss[[v]]), stringsAsFactors = FALSE))))
write_tsv(level_map, "design_levels.tsv")

dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = as.formula(opt$design))

# --- low-count filter ------------------------------------------------------------------------
# min_samples 0: the smallest group of the LAST design variable -- by DESeq2 convention the variable of
# interest (2026-12-13; was the first, which for "~ batch + condition" meant the batch groups)
if (min_samples <= 0) min_samples <- min(table(coldata[[vars[length(vars)]]]))
keep <- rowSums(counts(dds) >= min_count) >= min_samples
message(sprintf("filter: %d of %d genes have >= %g reads in >= %d samples", sum(keep), length(keep), min_count, min_samples))
dds <- dds[keep, ]

# --- fit once -----------------------------------------------------------------------------------
dds <- DESeq(dds)
saveRDS(dds, "dds.rds")

gene_name <- function(ids) {
  n <- ann$gene_name[match(ids, ann$gene_id)]
  ifelse(is.na(n), ids, n)
}
gene_biotype <- function(ids) {
  b <- if ("gene_biotype" %in% colnames(ann)) ann$gene_biotype[match(ids, ann$gene_id)] else NA
  ifelse(is.na(b), "unknown", b)
}
add_names <- function(m) {
  data.frame(gene_id = rownames(m), gene_name = gene_name(rownames(m)), gene_biotype = gene_biotype(rownames(m)), m,
             check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
}

# --- size factors (script 3) --------------------------------------------------------------------
# with tximport the offsets are gene-specific normalisation factors; their column geometric mean
# is the per-sample size factor shown here
nf <- normalizationFactors(dds)
sf <- if (is.null(nf)) sizeFactors(dds) else exp(colMeans(log(nf)))
size_factors_df <- tibble(sample = colnames(dds), size_factor = as.numeric(sf))
write_tsv(size_factors_df, "size_factors.tsv")
p_sf <- ggplot(size_factors_df, aes(x = sample, y = size_factor, group = 1)) +
  geom_point() + geom_line() +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = NULL, y = "Size factor", title = "DESeq2 size factors")
save_plot("size_factors", function() print(p_sf), 6, 4)

counts_raw  <- counts(dds, normalized = FALSE)
counts_norm <- counts(dds, normalized = TRUE)
write_tsv(add_names(counts_norm), "normalized_counts.tsv")

save_plot("counts_boxplot_raw_vs_normalized", function() {
  par(mfrow = c(1, 2), mar = c(8, 4, 3, 1))
  boxplot(log10(counts_raw + 1), notch = TRUE, las = 2, cex = .6,
          main = "Non-normalized read counts", ylab = "log10(read counts + 1)")
  boxplot(log10(counts_norm + 1), notch = TRUE, las = 2, cex = .6, col = "lightgreen",
          main = "Size-factor-normalized read counts", ylab = "log10(read counts + 1)")
}, 10, 5)

# violin raw vs normalised (script 6)
long_counts <- bind_rows(
  as.data.frame(counts_raw)  %>% rownames_to_column("gene") %>% pivot_longer(-gene, names_to = "sample", values_to = "counts") %>% mutate(scaled = "no"),
  as.data.frame(counts_norm) %>% rownames_to_column("gene") %>% pivot_longer(-gene, names_to = "sample", values_to = "counts") %>% mutate(scaled = "yes"))
p_violin <- ggplot(long_counts, aes(x = scaled, y = counts + 1, fill = scaled)) +
  geom_violin() + scale_y_log10() + theme_bw() +
  labs(x = "Gene counts scaled/normalised?", y = "Gene counts + 1 (raw or scaled)")
save_plot("counts_violin_raw_vs_normalized", function() print(p_violin), 5, 5)

# --- mean-SD relationship before / after VST (script 1) -----------------------------------------
mean_sd <- function(m) {
  data.frame(gene_average = rowMeans(m), gene_stdev = apply(m, 1, sd))
}
ms_raw <- mean_sd(counts_raw) %>% filter(gene_average > 0, gene_stdev > 0)
p_ms_raw <- ggplot(ms_raw, aes(x = log10(gene_average), y = log10(gene_stdev))) +
  geom_point(alpha = 0.3, size = 0.6) + theme_bw() +
  labs(x = "Gene count average (log10 scale)", y = "Gene count standard deviation (log10 scale)",
       title = "Mean - Standard deviation relationship\n(no variance stabilisation)")
save_plot("mean_sd_raw", function() print(p_ms_raw), 6, 5)

vsd <- varianceStabilizingTransformation(dds, blind = TRUE)   # blind: best practice for sample-level QC
vst_counts <- assay(vsd)
write_tsv(add_names(vst_counts), "vst_counts.tsv")
p_ms_vst <- ggplot(mean_sd(vst_counts), aes(x = gene_average, y = gene_stdev)) +
  geom_point(alpha = 0.3, size = 0.6) + theme_bw() +
  labs(x = "Gene count average (variance stabilised)", y = "Gene count standard deviation (variance stabilised)",
       title = "Mean - Standard deviation relationship\n(after variance stabilisation)")
save_plot("mean_sd_vst", function() print(p_ms_vst), 6, 5)

save_plot("dispersion_estimates", function() plotDispEsts(dds), 6, 5)

# --- PCA with the original mypca() (scripts 1 and 2) ----------------------------------------------
mypca <- function(x, center = TRUE, scale = TRUE) {
  # samples in rows, variables in columns; constant variables removed
  constant_val <- apply(x, 2, sd)
  x_reduced <- x[, constant_val > 0, drop = FALSE]
  SVD <- svd(scale(x_reduced, center = center, scale = scale))
  scores <- as.data.frame(SVD$u %*% diag(SVD$d, nrow = length(SVD$d)))
  rownames(scores) <- rownames(x)
  colnames(scores) <- paste0("PC", seq_len(ncol(scores)))
  loadings <- data.frame(SVD$v)
  colnames(loadings) <- paste0("PC", seq_len(ncol(loadings)))
  rownames(loadings) <- colnames(x_reduced)
  explained_var <- data.frame(exp_var = round((SVD$d^2) / sum(SVD$d^2) * 100, digits = 1))
  rownames(explained_var) <- paste0("PC", seq_len(nrow(explained_var)))
  list(scores = scores, loadings = loadings, explained_var = explained_var)
}

pca_results <- mypca(t(vst_counts), center = TRUE, scale = TRUE)
ev <- pca_results$explained_var
write_tsv(data.frame(PC = rownames(ev), explained_variance_pct = ev$exp_var,
                     cumulative_pct = cumsum(ev$exp_var)), "pca_explained_variance.tsv")
write_tsv(rownames_to_column(pca_results$scores, "sample"), "pca_scores.tsv")

p_scree <- ggplot(ev, aes(x = seq_len(nrow(ev)), y = exp_var)) +
  geom_bar(stat = "identity") + theme_bw() +
  scale_x_continuous(breaks = seq_len(nrow(ev))) +
  labs(x = "Principal Component number", y = "explained variance (%)", title = "Explained variance per component")
save_plot("pca_scree", function() print(p_scree), 6, 4)

colour_var <- vars[1]

# One score plot per pair of components. With n samples there are at most n - 1 informative PCs,
# and with 2 + 2 replicates PC2 and PC3 each show the spread of ONE replicate pair (2026-12-11):
# so PC1-PC2, PC1-PC3 and PC2-PC3 are all drawn. Axes keep the same scale (coord_fixed), so
# distances on the plot are true distances.
pc_plot <- function(scores, var_pct, a, b, title) {
  df <- scores %>% rownames_to_column("sample") %>% left_join(coldata, by = "sample")
  ggplot(df, aes(.data[[a]], .data[[b]], color = .data[[paste0(colour_var, "_label")]], label = sample)) +
    geom_point(size = 4) +
    geom_text(vjust = -1.1, size = 3, show.legend = FALSE) +
    xlab(sprintf("%s: %s%% variance", a, var_pct[a])) +
    ylab(sprintf("%s: %s%% variance", b, var_pct[b])) +
    # same scale on both axes (true distances), but the shorter axis is never under 30 % of the longer,
    # so a flat cloud (PC1 >> PC2) still has room for the sample labels
    coord_fixed(ratio = 1, xlim = lims(df[[a]], df[[b]]), ylim = lims(df[[b]], df[[a]])) + theme_bw() +
    labs(color = colour_var, title = title)
}
lims <- function(v, other) {
  half <- max(abs(v), 0.3 * max(abs(other)), 1e-9) * 1.35
  c(-half, half)
}
pc_pairs <- list(c("PC1", "PC2"), c("PC1", "PC3"), c("PC2", "PC3"))
draw_pc_pairs <- function(scores, var_pct, prefix, title) {
  for (pr in pc_pairs) {
    if (!all(pr %in% colnames(scores)) || any(var_pct[pr] <= 0)) {
      message(sprintf("%s: %s vs %s skipped (component not informative with %d samples)", prefix, pr[1], pr[2], nrow(scores)))
      next
    }
    p <- pc_plot(scores, var_pct, pr[1], pr[2], title)
    save_plot(sprintf("%s_%s_%s", prefix, pr[1], pr[2]), function() print(p), 7, 6)
  }
}

# (a) the original mypca(): all genes, each gene scaled to unit variance (scripts 1-2)
ev_pct <- setNames(ev$exp_var, rownames(ev))
draw_pc_pairs(pca_results$scores, ev_pct, "pca", "PCA score plot (all genes, scaled VST counts)")

# (b) DESeq2's plotPCA() method (script 11): the 500 most variable genes, VST, centred, NOT scaled.
#     Computed here with prcomp (same selection and centring as plotPCA) so PC3 is available too.
ntop <- min(500, nrow(vst_counts))
top_genes <- order(apply(vst_counts, 1, var), decreasing = TRUE)[seq_len(ntop)]
pca500 <- prcomp(t(vst_counts[top_genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
pv500 <- setNames(round(100 * pca500$sdev^2 / sum(pca500$sdev^2), 1), colnames(pca500$x))
scores500 <- as.data.frame(pca500$x)
write_tsv(rownames_to_column(scores500, "sample"), "pca_top500_scores.tsv")
write_tsv(data.frame(PC = names(pv500), explained_variance_pct = pv500, cumulative_pct = cumsum(pv500)),
          "pca_top500_explained_variance.tsv")
draw_pc_pairs(scores500, pv500, "pca_top500", sprintf("PCA, top %d variable genes (VST, not scaled; = plotPCA)", ntop))

# --- sample-to-sample distances (script 11) -----------------------------------------------------
sampleDists <- dist(t(vst_counts))
sampleDistMatrix <- as.matrix(sampleDists)
write_tsv(rownames_to_column(as.data.frame(sampleDistMatrix), "sample"), "sample_distances.tsv")
anno <- coldata[, paste0(vars, "_label"), drop = FALSE]
colnames(anno) <- vars
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
save_plot("sample_distance_heatmap", function() {
  pheatmap(sampleDistMatrix,
           clustering_distance_rows = sampleDists,
           clustering_distance_cols = sampleDists,
           annotation_col = anno, annotation_colors = annotation_palette(anno),
           col = colors, main = "Sample-to-sample distances (VST)", silent = FALSE)
}, 7, 6)

writeLines(capture.output(sessionInfo()), "deseq2_qc_sessionInfo.txt")
message("deseq2_qc: done")
