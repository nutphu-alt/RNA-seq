# Shared helpers for the RNA_seq pipeline's R steps (added 2026-12-11).
# Sourced by deseq2_qc.R, deseq2_de.R, enrichment.R and cluster_analysis.R from the same bin/ folder.

# Fixed seed: label placement (ggrepel) and network layouts (emapplot) are random -> same figure every run.
set.seed(1)

# Save one figure as PDF (vector, for papers) and PNG (quick look).
# draw: a function that draws the figure on the open device (print a ggplot, call pheatmap, ...).
# multipage = TRUE: one PDF with all pages, one PNG per page (<name>_01.png, <name>_02.png, ...).
save_plot <- function(name, draw, width = 7, height = 6, multipage = FALSE) {
  pdf(paste0(name, ".pdf"), width = width, height = height)
  tryCatch(draw(), finally = dev.off())
  png_file <- if (multipage) paste0(name, "_%02d.png") else paste0(name, ".png")
  if (capabilities("cairo")) {
    png(png_file, width = width, height = height, units = "in", res = 150, type = "cairo")
  } else {
    png(png_file, width = width, height = height, units = "in", res = 150)
  }
  tryCatch(draw(), finally = dev.off())
  invisible(name)
}

# Factor levels used in DESeq2 coefficient names must be syntactic R names ("4T1" is not).
# The sample sheet keeps the user's labels; this maps them to safe internal levels ("X4T1").
safe_level <- function(x) make.names(x)

# Parse "~ condition + batch" -> c("condition", "batch")
design_vars <- function(design_str) all.vars(as.formula(design_str))

# Read the sample sheet with sample names and labels kept exactly as written.
read_samplesheet <- function(path) {
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
}

# Write a data frame as a tab-separated file without row names or quotes.
write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# Distinct colours for the levels of each annotation column (for pheatmap annotation_colors).
annotation_palette <- function(ann_df) {
  pal <- c(RColorBrewer::brewer.pal(8, "Dark2"), RColorBrewer::brewer.pal(8, "Set2"))
  out <- list()
  for (v in colnames(ann_df)) {
    lv <- levels(factor(ann_df[[v]]))
    cols <- rep_len(pal, length(lv))
    names(cols) <- lv
    out[[v]] <- cols
  }
  out
}

# Parse "--key value" pairs into a named list; stops on a missing required key.
parse_args <- function(required = character()) {
  a <- commandArgs(trailingOnly = TRUE)
  out <- list()
  i <- 1
  while (i <= length(a)) {
    if (!startsWith(a[i], "--") || i == length(a)) stop("arguments must be --key value pairs; problem at '", a[i], "'")
    out[[sub("^--", "", a[i])]] <- a[i + 1]
    i <- i + 2
  }
  miss <- setdiff(required, names(out))
  if (length(miss)) stop("missing argument(s): ", paste0("--", miss, collapse = ", "))
  out
}

# Directory of the running script, so helpers can be sourced next to it.
script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
}
