#!/usr/bin/env Rscript
# GO and KEGG over-representation analysis for ONE contrast (RNA_seq pipeline, added 2026-12-11).
#
# From the author's earlier R scripts:
#   (14)   GO ORA (clusterProfiler)         enrichGO, simplify, dotplot / barplot / emapplot
#   (15)   KEGG ORA                         enrichKEGG on all DE genes
#   (15.1) KEGG for up / down separately    side-by-side dot plots
#   (16)   KEGG modules ORA                 enrichMKEGG
# Changes:
#   - mouse or human (org.Mm.eg.db / org.Hs.eg.db, KEGG mmu / hsa) instead of Arabidopsis;
#   - Ensembl gene ids -> Entrez ids with the local OrgDb (no biomaRt / internet), version suffix removed;
#   - universe = every gene DESeq2 tested (padj not NA), as in the scripts' "all genes" universe;
#   - GO is run per ontology (BP, CC, MF) so clusterProfiler::simplify() works -- in script (14)
#     simplify() was applied to a filtered ont = "ALL" result, which it rejects; GO is also run for
#     up- and down-regulated genes separately, like KEGG in (15.1);
#   - KEGG needs the KEGG website at run time: if it cannot be reached the KEGG part is skipped and
#     the reason written to <id>_kegg_status.txt, the GO results are still produced.
# Not carried over: (13) agriGO export (plant tool), (15.2) single-sample KEGG (no DE gene set).
#
# usage: enrichment.R --de <id>_de_all_genes.tsv --id 4T1_vs_B16 --species mouse --qvalue 0.05 --kegg true
#   (up / down / all gene sets = the 'direction' column of the DE table)

.f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))[1]
source(file.path(dirname(normalizePath(.f)), "rnaseq_helpers.R"))

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(AnnotationDbi)
  library(ggplot2)
  library(gridExtra)
  library(dplyr)
})

opt <- parse_args(c("de", "id", "species"))
qcut     <- as.numeric(if (is.null(opt$qvalue)) 0.05 else opt$qvalue)
run_kegg <- tolower(if (is.null(opt$kegg)) "true" else opt$kegg) == "true"
id <- opt$id

sp <- tolower(opt$species)
if (sp %in% c("mouse", "mus_musculus", "mmu")) {
  suppressPackageStartupMessages(library(org.Mm.eg.db)); orgdb <- org.Mm.eg.db; kegg_org <- "mmu"
} else if (sp %in% c("human", "homo_sapiens", "hsa")) {
  suppressPackageStartupMessages(library(org.Hs.eg.db)); orgdb <- org.Hs.eg.db; kegg_org <- "hsa"
} else {
  stop("species must be mouse or human (got '", opt$species, "')")
}

de <- read.delim(opt$de, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
de <- de[!is.na(de$padj), ]
de$ensembl <- sub("\\..*$", "", de$gene_id)          # ENSMUSG00000000001.5 -> ENSMUSG00000000001
entrez <- suppressMessages(mapIds(orgdb, keys = unique(de$ensembl), column = "ENTREZID",
                                  keytype = "ENSEMBL", multiVals = "first"))
de$entrez <- unname(entrez[de$ensembl])
mapped <- de[!is.na(de$entrez), ]
message(sprintf("%s: %d of %d tested genes have an Entrez id", id, nrow(mapped), nrow(de)))

universe <- unique(mapped$entrez)
# Gene sets = the DE table's own "direction" column (2026-12-11): the cutoffs, the log2FC type and the
# test are decided once, in deseq2_de, so these lists are exactly the table's up / down genes.
if (!"direction" %in% colnames(mapped)) stop(opt$de, " has no 'direction' column -- produced by an older deseq2_de.R?")
sets <- list(
  all  = unique(mapped$entrez[mapped$direction %in% c("up", "down")]),
  up   = unique(mapped$entrez[mapped$direction == "up"]),
  down = unique(mapped$entrez[mapped$direction == "down"])
)
write_tsv(data.frame(set = names(sets), n_genes_with_entrez = lengths(sets), universe = length(universe)),
          paste0(id, "_enrichment_input_sizes.tsv"))

has_rows <- function(x) !is.null(x) && nrow(as.data.frame(x)) > 0
empty_note <- function(file, what) writeLines(paste("No significant", what), file)

# --- GO ----------------------------------------------------------------------------------------------
go_all_tables <- list()
for (set in names(sets)) {
  genes <- sets[[set]]
  for (ont in c("BP", "CC", "MF")) {
    tag <- paste0(id, "_GO_", ont, "_", set)
    if (length(genes) < 5) { empty_note(paste0(tag, ".tsv"), sprintf("GO %s terms: fewer than 5 genes in '%s'", ont, set)); next }
    ego <- enrichGO(gene = genes, universe = universe, OrgDb = orgdb, keyType = "ENTREZID",
                    ont = ont, pAdjustMethod = "BH", qvalueCutoff = qcut, readable = TRUE, pool = FALSE)
    if (!has_rows(ego)) { empty_note(paste0(tag, ".tsv"), sprintf("GO %s terms for '%s'", ont, set)); next }
    tab <- as.data.frame(ego); tab$ONTOLOGY <- ont
    go_all_tables[[paste(set, ont)]] <- cbind(set = set, tab)
    write_tsv(tab, paste0(tag, ".tsv"))

    ego_s <- tryCatch(clusterProfiler::simplify(ego), error = function(e) { message("simplify failed: ", conditionMessage(e)); ego })
    write_tsv(as.data.frame(ego_s), paste0(tag, "_simplified.tsv"))
    save_plot(paste0(tag, "_dotplot"), function() print(dotplot(ego_s, showCategory = 20) + ggtitle(sprintf("%s GO %s (%s genes)", id, ont, set))), 8, 8)
    if (set == "all") {
      save_plot(paste0(tag, "_barplot"), function() print(barplot(ego_s, showCategory = 10) + ggtitle(sprintf("%s GO %s", id, ont))), 8, 6)
      if (nrow(as.data.frame(ego)) >= 2) {
        ego_t <- tryCatch(pairwise_termsim(ego, method = "JC"), error = function(e) NULL)
        if (!is.null(ego_t)) {
          save_plot(paste0(tag, "_emapplot"), function() print(emapplot(ego_t, showCategory = 30)), 10, 9)
        }
      }
    }
  }
}
if (length(go_all_tables)) write_tsv(bind_rows(go_all_tables), paste0(id, "_GO_all_ontologies.tsv"))

# --- KEGG (needs the KEGG website) ---------------------------------------------------------------------
kegg_status <- "KEGG: not run (params.run_kegg = false)"
if (run_kegg) {
  kegg_status <- "KEGG: done"
  kegg_res <- list()
  for (set in names(sets)) {
    genes <- sets[[set]]
    if (length(genes) < 5) { empty_note(paste0(id, "_KEGG_", set, ".tsv"), sprintf("KEGG pathways: fewer than 5 genes in '%s'", set)); next }
    ek <- tryCatch(enrichKEGG(gene = genes, universe = universe, organism = kegg_org, keyType = "ncbi-geneid",
                              minGSSize = 3, maxGSSize = 800, pAdjustMethod = "BH", qvalueCutoff = qcut,
                              use_internal_data = FALSE),
                   error = function(e) { kegg_status <<- paste("KEGG: failed --", conditionMessage(e)); NULL })
    if (startsWith(kegg_status, "KEGG: failed")) break      # website unreachable: stop trying
    if (!has_rows(ek)) { empty_note(paste0(id, "_KEGG_", set, ".tsv"), sprintf("KEGG pathways for '%s'", set)); next }
    ek <- setReadable(ek, OrgDb = orgdb, keyType = "ENTREZID")
    kegg_res[[set]] <- ek
    write_tsv(as.data.frame(ek), paste0(id, "_KEGG_", set, ".tsv"))
  }
  if (!is.null(kegg_res$all)) {
    save_plot(paste0(id, "_KEGG_all_dotplot"), function() print(dotplot(kegg_res$all, color = "qvalue", showCategory = 30, size = "Count") + ggtitle(paste(id, "KEGG (all DE genes)"))), 8, 9)
    save_plot(paste0(id, "_KEGG_all_barplot"), function() print(barplot(kegg_res$all, showCategory = 10) + ggtitle(paste(id, "KEGG"))), 8, 6)
  }
  if (!is.null(kegg_res$up) || !is.null(kegg_res$down)) {
    plots <- list()
    if (!is.null(kegg_res$up))   plots$up   <- dotplot(kegg_res$up,   color = "qvalue", showCategory = 30, size = "Count", title = "KEGG Upregulated Genes")
    if (!is.null(kegg_res$down)) plots$down <- dotplot(kegg_res$down, color = "qvalue", showCategory = 30, size = "Count", title = "KEGG Downregulated Genes")
    save_plot(paste0(id, "_KEGG_up_down_dotplot"), function() grid.arrange(grobs = plots, ncol = length(plots)), 8 * length(plots), 9)
  }

  # KEGG modules (script 16)
  if (startsWith(kegg_status, "KEGG: done") && length(sets$all) >= 5) {
    mk <- tryCatch(enrichMKEGG(gene = sets$all, universe = universe, organism = kegg_org, keyType = "ncbi-geneid",
                               minGSSize = 10, maxGSSize = 500, pAdjustMethod = "BH", qvalueCutoff = qcut),
                   error = function(e) { message("KEGG modules failed: ", conditionMessage(e)); NULL })
    if (has_rows(mk)) {
      write_tsv(as.data.frame(mk), paste0(id, "_KEGG_modules_all.tsv"))
      save_plot(paste0(id, "_KEGG_modules_dotplot"), function() print(dotplot(mk, color = "qvalue", showCategory = 10, size = "Count")), 8, 6)
    } else {
      empty_note(paste0(id, "_KEGG_modules_all.tsv"), "KEGG modules")
    }
  }
}
writeLines(kegg_status, paste0(id, "_kegg_status.txt"))
message(kegg_status)
writeLines(capture.output(sessionInfo()), paste0(id, "_enrichment_sessionInfo.txt"))
