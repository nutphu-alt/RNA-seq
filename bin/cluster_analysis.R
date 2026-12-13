#!/usr/bin/env Rscript
# Cluster analysis of DE genes across ALL conditions (RNA_seq pipeline, added 2026-12-11).
#
# From the author's earlier script (17) Cluster analysis.R:
#   - DE genes = union over every pair of conditions (padj < p and |log2FC| > f), normalised counts
#   - row-scaled data; samples clustered by Spearman, genes by Pearson correlation (complete linkage)
#   - sample and gene dendrograms, heatmap.2 with both dendrograms
#   - gene clusters cut at heights 0.5 / 1.0 / 1.5 and into k clusters, coloured bars (dendextend)
#   - cluster cores (mean profile per cluster) and the genes of each cluster around their core
# Changes: the model comes from deseq2_qc (dds.rds, no second DESeq() run); genes are clustered on
# log2(normalised counts + 1) instead of raw normalised counts (2026-12-11 review); the variable, cutoffs and
# k are parameters; the per-cluster profile plot is drawn for EVERY cluster (the script drew cluster 5
# only); colours are blue-white-red instead of red-green (readable with red-green colour blindness);
# a gene -> cluster table is written. With two conditions the union is just the one contrast, and
# the sample tree mostly mirrors the conditions -- the step is most informative with >= 3 conditions.
#
# usage: cluster_analysis.R --dds dds.rds --annotation gene_annotation.tsv --variable condition
#                           --padj 0.01 --lfc 2 --k 5

.f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))[1]
source(file.path(dirname(normalizePath(.f)), "rnaseq_helpers.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(gplots)
  library(dendextend)
  library(reshape2)
  library(ggplot2)
})

opt <- parse_args(c("dds", "annotation", "variable"))
p  <- as.numeric(if (is.null(opt$padj)) 0.01 else opt$padj)
f  <- as.numeric(if (is.null(opt$lfc)) 2 else opt$lfc)
k  <- as.integer(if (is.null(opt$k)) 5 else opt$k)
v  <- opt$variable

dds <- readRDS(opt$dds)
ann <- read.delim(opt$annotation, colClasses = "character", quote = "")
gene_name <- function(ids) { n <- ann$gene_name[match(ids, ann$gene_id)]; ifelse(is.na(n), ids, n) }
gene_biotype <- function(ids) {
  b <- if ("gene_biotype" %in% colnames(ann)) ann$gene_biotype[match(ids, ann$gene_id)] else NA
  ifelse(is.na(b), "unknown", b)
}
if (!v %in% colnames(colData(dds))) stop("variable '", v, "' is not in the design")

# --- DE genes over every pair of conditions --------------------------------------------------------
lv <- levels(dds[[v]])
if (length(lv) < 2) stop("cluster analysis needs at least 2 levels of ", v)
selected <- character()
pair_counts <- data.frame()
for (i in seq_len(length(lv) - 1)) for (j in (i + 1):length(lv)) {
  res <- results(dds, contrast = c(v, lv[i], lv[j]), alpha = p)   # independent filtering tuned to the padj cutoff (2026-12-13)
  hit <- rownames(res)[!is.na(res$padj) & res$padj < p & abs(res$log2FoldChange) > f]
  pair_counts <- rbind(pair_counts, data.frame(pair = paste(lv[i], lv[j], sep = "&"), n_genes = length(hit)))
  selected <- union(selected, hit)
}
write_tsv(pair_counts, "cluster_pairwise_de_counts.tsv")
message(sprintf("cluster analysis: %d DE genes (padj < %g, |log2FC| > %g) over %d pair(s)", length(selected), p, f, nrow(pair_counts)))

# 2026-12-11 review: clustered on log2(normalised counts + 1). Script 17 z-scored the raw normalised counts,
# where one very high value dominates a gene's Pearson correlation; on the log scale fold changes are
# symmetric (2x up and 2x down are equally far from the mean).
DEgenes <- log2(counts(dds, normalized = TRUE)[selected, , drop = FALSE] + 1)
DEgenes <- DEgenes[apply(DEgenes, 1, sd) > 0, , drop = FALSE]
if (nrow(DEgenes) < 3) {
  writeLines(sprintf("Cluster analysis skipped: %d DE genes (need >= 3).", nrow(DEgenes)), "cluster_analysis_skipped.txt")
  quit(save = "no", status = 0)
}
scaledata <- t(scale(t(DEgenes)))
sample_labels <- paste0(colnames(dds), " (", as.character(colData(dds)[[paste0(v, "_label")]]), ")")

# --- trees -------------------------------------------------------------------------------------------
hc <- hclust(as.dist(1 - cor(scaledata, method = "spearman")), method = "complete")   # samples
hr <- hclust(as.dist(1 - cor(t(scaledata), method = "pearson")), method = "complete")  # genes
sampleTree <- as.dendrogram(hc)
geneTree   <- as.dendrogram(hr)
save_plot("cluster_sample_tree", function() plot(sampleTree, main = "Sample Clustering (Spearman)", ylab = "Height"), 7, 5)
save_plot("cluster_gene_tree", function() plot(geneTree, leaflab = "none", main = "Gene Clustering (Pearson)", ylab = "Height"), 9, 5)

heat_cols <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
save_plot("cluster_heatmap", function() {
  heatmap.2(DEgenes, Rowv = geneTree, Colv = sampleTree, col = heat_cols, scale = "row",
            margins = c(10, 7), cexCol = 0.8, labRow = FALSE, labCol = sample_labels,
            main = "DE genes (row z-score of log2 counts)", trace = "none")
}, 8, 9)

# --- cutting the gene tree ------------------------------------------------------------------------------
cuts_h <- sapply(c(0.5, 1.0, 1.5), function(h) cutree(hr, h = h))
colnames(cuts_h) <- c("h0.5", "h1.0", "h1.5")
k_use <- max(1, min(k, nrow(DEgenes) - 1))
if (k_use != k) message(sprintf("k reduced from %d to %d (only %d genes)", k, k_use, nrow(DEgenes)))
hclustk <- cutree(hr, k = k_use)
write_tsv(data.frame(n_clusters_h0.5 = length(unique(cuts_h[, 1])), n_clusters_h1.0 = length(unique(cuts_h[, 2])),
                     n_clusters_h1.5 = length(unique(cuts_h[, 3])), k = k_use), "cluster_counts.tsv")

save_plot("cluster_gene_tree_cut_heights", function() {
  plot(geneTree, leaflab = "none", main = "Gene Clustering", ylab = "Height")
  colored_bars(cuts_h, geneTree, sort_by_labels_order = TRUE, y_shift = -0.1,
               rowLabels = c("h=0.5", "h=1.0", "h=1.5"), cex.rowLabels = 0.7)
  abline(h = c(1.5, 1.0, 0.5), lty = 2, col = "grey")
}, 9, 6)
save_plot("cluster_gene_tree_k", function() {
  plot(geneTree, leaflab = "none", main = sprintf("Gene Clustering (k = %d)", k_use), ylab = "Height")
  colored_bars(hclustk, geneTree, sort_by_labels_order = TRUE, y_shift = -0.1,
               rowLabels = paste0("k=", k_use), cex.rowLabels = 0.7)
}, 9, 6)

clustColBar <- rainbow(length(unique(hclustk)), start = 0.1, end = 0.9)[as.vector(hclustk)]
save_plot("cluster_heatmap_k", function() {
  heatmap.2(DEgenes, Rowv = geneTree, Colv = sampleTree, col = heat_cols, scale = "row",
            margins = c(10, 7), cexCol = 0.8, labRow = FALSE, labCol = sample_labels,
            main = sprintf("DE genes, k = %d clusters", k_use), trace = "none",
            RowSideColors = clustColBar, key = FALSE)
}, 8, 9)

write_tsv(data.frame(gene_id = rownames(DEgenes), gene_name = gene_name(rownames(DEgenes)),
                     gene_biotype = gene_biotype(rownames(DEgenes)),
                     cluster_k = hclustk[rownames(DEgenes)], cuts_h[rownames(DEgenes), , drop = FALSE],
                     check.names = FALSE), "gene_clusters.tsv")

# --- cluster cores and per-cluster profiles ----------------------------------------------------------------
clust.core <- function(i, dat, clusters) colMeans(dat[clusters == i, , drop = FALSE])
cl_ids <- sort(unique(hclustk))
cores <- sapply(cl_ids, clust.core, scaledata, hclustk)
colnames(cores) <- cl_ids
moltenCores <- melt(cores)
colnames(moltenCores) <- c("sample", "cluster", "value")
p_cores <- ggplot(moltenCores, aes(x = sample, y = value, group = cluster, colour = as.factor(cluster))) +
  geom_point() + geom_line() + theme_bw() +
  labs(x = "Sample", y = "Expression (row z-score)", title = "Cluster Expression of the samples", color = "Cluster") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot("cluster_cores", function() print(p_cores), 8, 5)

save_plot("cluster_profiles", function() {
  for (cl in cl_ids) {
    clust <- t(scaledata[hclustk == cl, , drop = FALSE])
    molten <- melt(clust)
    colnames(molten) <- c("sample", "gene", "value")
    core <- moltenCores[moltenCores$cluster == cl, ]
    print(ggplot(molten, aes(x = sample, y = value)) +
            geom_line(color = "grey", aes(group = gene)) +
            geom_line(data = core, aes(sample, value, group = cluster), color = "blue", inherit.aes = FALSE) +
            geom_point(data = core, aes(sample, value), color = "blue", inherit.aes = FALSE) +
            theme_bw() + labs(x = "Samples", y = "Expression (row z-score)",
                              title = paste0("Cluster ", cl, " consisting ", ncol(clust), " genes")) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1)))
  }
}, 8, 5, multipage = TRUE)

writeLines(capture.output(sessionInfo()), "cluster_analysis_sessionInfo.txt")
