#!/usr/bin/env Rscript
# Gene-level counts and TPM from Salmon (RNA_seq pipeline, added 2026-12-11).
#
# Replaces Neoantigen-discovery-V.2's bin/salmon_tpm.py. Same TPM rule (gene TPM = sum of its transcripts' TPM,
# tximport summarizeToGene), but:
#   - genes are keyed by gene_id (gene_name kept as a column): gene names are not unique;
#   - estimated COUNTS are written too, and the tximport object is saved for DESeq2
#     (DESeqDataSetFromTximport uses the counts plus the average transcript lengths as an offset).
#
# usage: tximport_genes.R <tx2gene.tsv> <samplesheet.csv> <tpm_threshold> <quant_dir> [<quant_dir> ...]
#   tx2gene.tsv     transcript_id <TAB> gene_id <TAB> gene_name [<TAB> gene_biotype]   (salmon_reference, no header)
#   samplesheet     the pipeline's sample sheet: sample,condition,fastq_1,fastq_2[,...]
#   tpm_threshold   gene_tpm_expressed.tsv keeps genes with mean_TPM >= this (<= 0 keeps all)
#   quant_dir       Salmon output folder named by sample id (quant.sf, lib_format_counts.json)
#
# writes: txi.rds, gene_annotation.tsv, gene_counts.tsv, gene_tpm.tsv, gene_tpm_expressed.tsv,
#         gene_lengths.tsv, salmon_library_summary.tsv,
#         gene_biotype_summary.tsv (% of reads per gene type + mitochondrial %, per sample),
#         gene_biotype_composition.{pdf,png}, gene_biotype_mqc.tsv + mito_percent_mqc.tsv (MultiQC)
# Gene types (2026-12-11): every gene table carries gene_biotype (Ensembl gene_biotype / GENCODE gene_type)

.f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))[1]
source(file.path(dirname(normalizePath(.f)), "rnaseq_helpers.R"))

suppressPackageStartupMessages({
  library(tximport)
  library(jsonlite)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("usage: tximport_genes.R <tx2gene.tsv> <samplesheet.csv> <tpm_threshold> <quant_dir>...")
}
tx2gene_path <- args[1]
ss_path      <- args[2]
threshold    <- suppressWarnings(as.numeric(args[3]))
if (is.na(threshold)) stop("tpm_threshold is not numeric: '", args[3], "'")
qdirs        <- sub("/+$", "", args[-(1:3)])
names(qdirs) <- basename(qdirs)

# --- sample sheet: sample order = sheet order ---------------------------------------------------
ss <- read.csv(ss_path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
missing <- setdiff(ss$sample, names(qdirs))
if (length(missing)) stop("no Salmon folder for sample(s): ", paste(missing, collapse = ", "))
extra <- setdiff(names(qdirs), ss$sample)
if (length(extra)) stop("Salmon folder(s) not in the sample sheet: ", paste(extra, collapse = ", "))
qdirs <- qdirs[ss$sample]
files <- file.path(qdirs, "quant.sf")
names(files) <- ss$sample
if (!all(file.exists(files))) stop("missing quant.sf: ", paste(files[!file.exists(files)], collapse = ", "))

# --- transcript -> gene -----------------------------------------------------------------------
tx2 <- read.delim(tx2gene_path, header = FALSE, colClasses = "character", quote = "",
                  col.names = c("transcript_id", "gene_id", "gene_name", "gene_biotype"), fill = TRUE)
tx2$gene_name[is.na(tx2$gene_name)] <- ""
tx2$gene_biotype[is.na(tx2$gene_biotype) | tx2$gene_biotype == ""] <- "unknown"

# gene_id -> gene_name: the first non-empty name in the GTF; gene_id when the gene has none
ann <- unique(tx2[tx2$gene_name != "", c("gene_id", "gene_name")])
ann <- ann[!duplicated(ann$gene_id), ]
all_genes <- unique(tx2$gene_id)
gene_annotation <- data.frame(gene_id = all_genes,
                              gene_name = ann$gene_name[match(all_genes, ann$gene_id)],
                              stringsAsFactors = FALSE)
gene_annotation$gene_name[is.na(gene_annotation$gene_name)] <- gene_annotation$gene_id[is.na(gene_annotation$gene_name)]
bt <- tx2[!duplicated(tx2$gene_id), c("gene_id", "gene_biotype")]          # one gene type per gene (GTF gene level)
gene_annotation$gene_biotype <- bt$gene_biotype[match(gene_annotation$gene_id, bt$gene_id)]

# every transcript Salmon quantified must be in tx2gene (same GTF -> same set)
q1 <- read.delim(files[1], colClasses = c(Name = "character"))
not_mapped <- setdiff(q1$Name, tx2$transcript_id)
if (length(not_mapped)) {
  stop(length(not_mapped), " transcript(s) in ", files[1], " are not in tx2gene, e.g. ",
       paste(head(not_mapped, 3), collapse = ", "), " -- stale Salmon reference cache?")
}

txi <- tximport(files, type = "salmon", tx2gene = tx2[, c("transcript_id", "gene_id")])

# --- checks -----------------------------------------------------------------------------------
tpm_sums <- colSums(txi$abundance)
bad <- abs(tpm_sums - 1e6) > 1e3
if (any(bad)) stop("TPM does not sum to ~1e6 for: ", paste(names(tpm_sums)[bad], collapse = ", "))

lib_rows <- lapply(ss$sample, function(s) {
  lf <- file.path(qdirs[[s]], "lib_format_counts.json")
  mi <- file.path(qdirs[[s]], "aux_info", "meta_info.json")
  l  <- if (file.exists(lf)) fromJSON(lf) else list()
  m  <- if (file.exists(mi)) fromJSON(mi) else list()
  g  <- function(x, k) if (!is.null(x[[k]])) as.character(x[[k]])[1] else NA_character_
  data.frame(sample = s,
             expected_format = g(l, "expected_format"),
             compatible_fragment_ratio = g(l, "compatible_fragment_ratio"),
             num_compatible_fragments = g(l, "num_compatible_fragments"),
             num_assigned_fragments = g(l, "num_assigned_fragments"),
             num_processed = g(m, "num_processed"),
             percent_mapped = g(m, "percent_mapped"),
             stringsAsFactors = FALSE)
})
lib <- do.call(rbind, lib_rows)
for (i in seq_len(nrow(lib))) {
  r <- suppressWarnings(as.numeric(lib$compatible_fragment_ratio[i]))
  message(sprintf("%s: library type %s, compatible fragment ratio %s",
                  lib$sample[i], lib$expected_format[i], lib$compatible_fragment_ratio[i]))
  if (!is.na(r) && r < 0.8) {
    warning(sprintf("%s: only %.1f%% of fragments agree with the library type -- check params.salmon_libtype",
                    lib$sample[i], 100 * r))
  }
}
fmt <- unique(na.omit(lib$expected_format))
if (length(fmt) > 1) {
  warning("samples have different library types (", paste(fmt, collapse = ", "),
          ") -- strandedness differs between samples; fine for counting, but note it as a batch difference")
}

# --- tables -----------------------------------------------------------------------------------
with_names <- function(m) {
  ga <- gene_annotation[match(rownames(m), gene_annotation$gene_id), ]
  out <- data.frame(gene_id = rownames(m), gene_name = ga$gene_name, gene_biotype = ga$gene_biotype, m,
                    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

counts_df <- with_names(txi$counts)
tpm_df    <- with_names(txi$abundance)
tpm_df$mean_TPM <- rowMeans(txi$abundance)
len_df    <- with_names(txi$length)
expressed <- if (threshold > 0) tpm_df[tpm_df$mean_TPM >= threshold, ] else tpm_df

write.table(gene_annotation, "gene_annotation.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(counts_df, "gene_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tpm_df, "gene_tpm.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(expressed, "gene_tpm_expressed.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(len_df, "gene_lengths.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(lib, "salmon_library_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(txi, "txi.rds")

# --- gene types: share of reads per sample (2026-12-11) -----------------------------------------------
# Estimated reads per gene type, as % of the sample's reads. Types that never reach 0.5 % in any sample are
# pooled as "other". Mitochondrial = genes named mt-* (mouse) / MT-* (human), counted over every gene type
# (mt-encoded mRNAs, rRNAs and tRNAs): a high value points to damaged / dying cells.
cnt <- txi$counts
bt_gene <- gene_annotation$gene_biotype[match(rownames(cnt), gene_annotation$gene_id)]
by_type <- rowsum(cnt, group = bt_gene)
pct <- sweep(by_type, 2, colSums(cnt), "/") * 100
keep_types <- rownames(pct)[apply(pct, 1, max) >= 0.5]
other <- colSums(pct[!rownames(pct) %in% keep_types, , drop = FALSE])
pct_main <- rbind(pct[keep_types, , drop = FALSE], other = other)
pct_main <- pct_main[order(-rowMeans(pct_main)), , drop = FALSE]
pct_main <- pct_main[c(setdiff(rownames(pct_main), "other"), "other"), , drop = FALSE]
mt_genes <- grepl("^mt-", gene_annotation$gene_name[match(rownames(cnt), gene_annotation$gene_id)], ignore.case = TRUE)
mito_pct <- colSums(cnt[mt_genes, , drop = FALSE]) / colSums(cnt) * 100
summary_df <- data.frame(gene_biotype = c(rownames(pct_main), "mitochondrial (mt- genes, all types)"),
                         rbind(round(pct_main, 3), round(mito_pct, 3)), check.names = FALSE)
write_tsv(summary_df, "gene_biotype_summary.tsv")

long <- data.frame(sample = rep(colnames(pct_main), each = nrow(pct_main)),
                   gene_biotype = rep(rownames(pct_main), times = ncol(pct_main)),
                   pct = as.vector(pct_main))
long$sample <- factor(long$sample, levels = colnames(pct_main))
long$gene_biotype <- factor(long$gene_biotype, levels = rev(rownames(pct_main)))
pal_bt <- setNames(rep_len(c(RColorBrewer::brewer.pal(8, "Dark2"), RColorBrewer::brewer.pal(8, "Set2")), nrow(pct_main)),
                   rownames(pct_main))
pal_bt["other"] <- "grey70"
p_bt <- ggplot(long, aes(x = sample, y = pct, fill = gene_biotype)) +
  geom_col(width = 0.75) + scale_fill_manual(values = pal_bt) + theme_bw() +
  labs(x = NULL, y = "% of estimated reads", fill = "Gene type",
       title = "Reads per gene type",
       subtitle = paste0("mitochondrial: ", paste(sprintf("%s %.1f%%", names(mito_pct), mito_pct), collapse = ", "))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot("gene_biotype_composition", function() print(p_bt), 8, 5.5)

# MultiQC custom content (picked up by the multiqc step)
mqc_bt <- c("# id: 'gene_biotype'",
            "# section_name: 'Gene types'",
            "# description: 'Estimated reads per gene type (Salmon + tximport). Types under 0.5 % in every sample are pooled as other.'",
            "# plot_type: 'bargraph'",
            "# pconfig:",
            "#     id: 'gene_biotype_bargraph'",
            "#     title: 'Reads per gene type'",
            "#     ylab: 'Estimated reads'",
            paste(c("Sample", rownames(pct_main)), collapse = "\t"))
cnt_main <- rbind(by_type[keep_types, , drop = FALSE],
                  other = colSums(by_type[!rownames(by_type) %in% keep_types, , drop = FALSE]))[rownames(pct_main), , drop = FALSE]
for (s in colnames(cnt_main)) mqc_bt <- c(mqc_bt, paste(c(s, round(cnt_main[, s])), collapse = "\t"))
writeLines(mqc_bt, "gene_biotype_mqc.tsv")
writeLines(c("# id: 'mito_percent'",
             "# plot_type: 'generalstats'",
             "# pconfig:",
             "#     - mito_pct:",
             "#         title: '% mito'",
             "#         description: '% of estimated reads on mitochondrial (mt-) genes'",
             "#         max: 100",
             "#         min: 0",
             "#         suffix: '%'",
             "#         format: '{:,.1f}'",
             "Sample\tmito_pct",
             paste(names(mito_pct), round(mito_pct, 2), sep = "\t")), "mito_percent_mqc.tsv")

message(sprintf("tximport: %d genes x %d samples; %d genes with mean_TPM >= %s",
                nrow(counts_df), ncol(txi$counts), nrow(expressed), format(threshold)))
