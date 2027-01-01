#!/usr/bin/env Rscript
# 02_heatmap_pheatmap.R -- CDR-H3 residue-composition heatmap with hierarchical
# clustering, and export of everything needed to rebuild the figure exactly.
#
# This is the canonical clustering engine for the module: pheatmap produced the
# original figure, so its dendrogram leaf order is what the published panel
# shows. Script 03 reads the CSVs written here and assembles the Excel source
# data workbook, so the workbook and the figure can never drift apart.
#
# Input : data/raw/combined.csv
# Output: results/figures/heatmap_average.{png,pdf}
#         data/derived/heatmap_matrix_zscore.csv   (as plotted, dendrogram order)
#         data/derived/heatmap_matrix_raw.csv      (raw %, dendrogram order)
#         data/derived/dendrogram_order_rows.csv   (amino acids + cluster cuts)
#         data/derived/dendrogram_order_cols.csv   (positions + cluster cuts)
#
# Usage: Rscript scripts/02_heatmap_pheatmap.R

suppressPackageStartupMessages({
  library(pheatmap)
})

# ---- paths: relative to the module root, no setwd() ------------------------
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root <- dirname(here)

raw_dir     <- file.path(root, "data", "raw")
derived_dir <- file.path(root, "data", "derived")
fig_dir     <- file.path(root, "results", "figures")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,     recursive = TRUE, showWarnings = FALSE)

AA20 <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]

# ---- load ------------------------------------------------------------------
perc <- read.csv(file.path(raw_dir, "combined.csv"), stringsAsFactors = FALSE)

stopifnot(all(c("AA_length", "position") %in% names(perc)))
missing_aa <- setdiff(AA20, names(perc))
if (length(missing_aa)) stop("missing amino acid columns: ", paste(missing_aa, collapse = ", "))

perc$ID <- paste0(perc$AA_length, "AA_", perc$position)
if (anyDuplicated(perc$ID)) stop("duplicate (AA_length, position) keys in combined.csv")
rownames(perc) <- perc$ID

# select the 20 amino acid columns BY NAME.
# The original script used perc[, c(-1, -2, -23)], which silently breaks if the
# column order ever changes; naming them is equivalent here and safe.
mat_raw <- as.matrix(perc[, AA20])

# each row is a composition over the 20 amino acids and must sum to 100 %
rs <- rowSums(mat_raw)
if (max(abs(rs - 100)) > 1e-6) {
  warning("row sums deviate from 100 %: max |dev| = ", signif(max(abs(rs - 100)), 3))
}

# ---- orient and scale ------------------------------------------------------
# Rows of the plot are amino acids, columns are (length, position) combinations.
m <- t(mat_raw)   # 20 x 272

# pheatmap(scale = "column") z-scores each column, i.e. each CDR-H3 position is
# centred and scaled across the 20 amino acids. (The original script's comment
# said "Scale rows"; the code said column, and column is what is wanted here.)
zscore_cols <- function(x) {
  mu <- colMeans(x)
  sdv <- apply(x, 2, stats::sd)   # n-1 denominator, same as base::scale
  if (any(sdv == 0)) stop("zero-variance column(s): ", paste(colnames(x)[sdv == 0], collapse = ", "))
  sweep(sweep(x, 2, mu, "-"), 2, sdv, "/")
}
m_scaled <- zscore_cols(m)

# ---- column annotation: positional region ----------------------------------
# The original call passed annotation_legend = TRUE but supplied no annotation,
# so nothing was drawn. Annotating each position with its CDR-H3 region makes
# the clustering interpretable.
assign_region <- function(L, p) {
  if (p == 1) return("N1")
  if (p == 2) return("N2")
  if (p == 3) return("N3")
  if (p %in% c(4, 5)) return("N4_5")
  if (p == L)     return("C0")
  if (p == L - 1) return("C1")
  if (p == L - 2) return("C2")
  if (p == L - 3) return("C3")
  if (p == L - 4) return("C4")
  "MID"
}
region_order <- c("N1", "N2", "N3", "N4_5", "MID", "C4", "C3", "C2", "C1", "C0")
regions <- mapply(assign_region, perc$AA_length, perc$position)

ann_col <- data.frame(
  region    = factor(regions, levels = region_order),
  CDR3_len  = perc$AA_length,
  row.names = perc$ID
)
region_cols <- setNames(
  colorRampPalette(c("#2c7bb6", "#abd9e9", "#eeeeee", "#fdae61", "#d7191c"))(length(region_order)),
  region_order
)
ann_colors <- list(
  region   = region_cols,
  CDR3_len = colorRampPalette(c("#f7f7f7", "#252525"))(100)
)

# ---- colour breaks ---------------------------------------------------------
# We z-score above and pass scale = "none" so that the exact matrix being drawn
# can be exported. That changes one thing that must be put back by hand:
# pheatmap centres its colour breaks on zero only when scale is "row"/"column"
# (see pheatmap:::generate_breaks, which is called with center = scale != "none").
#
# These z-scores are strongly asymmetric -- range about -1.37 to +4.25, because
# at any position 19 amino acids sit a little below the mean and at most one sits
# far above it. With scale = "none" pheatmap would therefore spread the ramp over
# [-1.37, +4.25] and put WHITE AT +1.44 rather than at 0, which on a
# blue-white-red diverging scale reads as "depleted" for genuinely average cells.
#
# Passing symmetric breaks restores the original scale = "column" behaviour:
# white at 0, equal dynamic range either side.
n_colors <- 255
lim <- max(abs(range(m_scaled, na.rm = TRUE)))
breaks_sym <- seq(-lim, lim, length.out = n_colors + 1)

# ---- heatmap ---------------------------------------------------------------
# The original wrote png(width = 6000, height = 3000) with no `res`, which at
# the default 72 dpi is an 83 x 42 inch canvas -- fontsize 24 came out
# hair-thin. Size is now given in inches at 300 dpi.
heat_args <- list(
  mat                       = m_scaled,
  cluster_rows              = TRUE,
  cluster_cols              = TRUE,
  clustering_distance_rows  = "euclidean",
  clustering_distance_cols  = "euclidean",
  clustering_method         = "average",
  scale                     = "none",   # already z-scored above, so we can export
                                        # the exact matrix that gets drawn
  color                     = colorRampPalette(c("blue", "white", "red"))(n_colors),
  breaks                    = breaks_sym,
  annotation_col            = ann_col,
  annotation_colors         = ann_colors,
  annotation_legend         = TRUE,
  border_color              = NA,
  fontsize                  = 9,
  fontsize_row              = 11,
  fontsize_col              = 4.5,
  main                      = "CDR-H3 residue composition (z-score per position), average linkage"
)

png(file.path(fig_dir, "heatmap_average.png"), width = 20, height = 7,
    units = "in", res = 300)
ph <- do.call(pheatmap, c(heat_args, list(silent = FALSE)))
dev.off()

pdf(file.path(fig_dir, "heatmap_average.pdf"), width = 20, height = 7)
do.call(pheatmap, heat_args)
dev.off()

# ---- export the plotted matrix and the dendrogram orders -------------------
row_ord <- ph$tree_row$order    # amino acids, top -> bottom as drawn
col_ord <- ph$tree_col$order    # positions,  left -> right as drawn
row_lab <- rownames(m_scaled)[row_ord]
col_lab <- colnames(m_scaled)[col_ord]

write.csv(
  data.frame(m_scaled[row_ord, col_ord, drop = FALSE], check.names = FALSE),
  file.path(derived_dir, "heatmap_matrix_zscore.csv")
)
write.csv(
  data.frame(m[row_ord, col_ord, drop = FALSE], check.names = FALSE),
  file.path(derived_dir, "heatmap_matrix_raw.csv")
)

# cluster memberships at several cut heights, so the figure's blocks can be
# described quantitatively rather than by eye
# Cut range goes to 12 because the published panel's positional brackets
# (position 1, 2, 3, n-3, n-2, n-1, n, and the 4..n-4 block) are only fully
# resolved at k = 12 on the column tree; k <= 6 merges several of them.
K <- 2:12
cuts_row <- as.data.frame(lapply(K, function(k) cutree(ph$tree_row, k = k)))
names(cuts_row) <- paste0("cluster_k", K)
row_out <- data.frame(
  amino_acid = rownames(m_scaled),
  plot_order = match(rownames(m_scaled), row_lab),
  cuts_row,
  row.names  = NULL
)
row_out <- row_out[order(row_out$plot_order), ]
write.csv(row_out, file.path(derived_dir, "dendrogram_order_rows.csv"), row.names = FALSE)

cuts_col <- as.data.frame(lapply(K, function(k) cutree(ph$tree_col, k = k)))
names(cuts_col) <- paste0("cluster_k", K)
col_out <- data.frame(
  ID         = colnames(m_scaled),
  AA_length  = perc[colnames(m_scaled), "AA_length"],
  position   = perc[colnames(m_scaled), "position"],
  region     = as.character(ann_col[colnames(m_scaled), "region"]),
  plot_order = match(colnames(m_scaled), col_lab),
  cuts_col,
  row.names  = NULL
)
col_out <- col_out[order(col_out$plot_order), ]
write.csv(col_out, file.path(derived_dir, "dendrogram_order_cols.csv"), row.names = FALSE)

cat("wrote:\n")
cat("  results/figures/heatmap_average.png / .pdf\n")
cat("  data/derived/heatmap_matrix_zscore.csv  (", nrow(m_scaled), "x", ncol(m_scaled), ")\n")
cat("  data/derived/heatmap_matrix_raw.csv\n")
cat("  data/derived/dendrogram_order_rows.csv\n")
cat("  data/derived/dendrogram_order_cols.csv\n")
cat("\nz-score range : [", format(min(m_scaled), digits = 4), ",",
    format(max(m_scaled), digits = 4), "]\n")
cat("colour breaks : [", format(-lim, digits = 4), ",", format(lim, digits = 4),
    "]  -> white at 0 (symmetric)\n")
cat("\nrow (amino acid) order as drawn:\n  ", paste(row_lab, collapse = " "), "\n")
cat("\nregion composition of the 2-cluster column split:\n")
print(table(col_out$region, col_out$cluster_k2))
