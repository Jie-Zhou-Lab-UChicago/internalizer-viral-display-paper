#!/usr/bin/env Rscript
# 04_compare_to_original.R -- prove that the refactored heatmap reproduces the
# original one.
#
# Runs the pheatmap() call exactly as written in
# scripts/00_original_script_ARCHIVED.R (positional column drop,
# scale = "column") alongside the refactored call from
# scripts/02_heatmap_pheatmap.R (name-based selection, pre-scaled,
# scale = "none" with explicit symmetric breaks), and compares:
#
#   1. the 20 selected amino acid columns
#   2. the scaled matrix, cell by cell
#   3. the dendrogram leaf order on both margins
#   4. the merge heights on both margins
#   5. the colour breaks
#
# Exits non-zero if any of them differ beyond floating-point tolerance.
#
# Usage: Rscript scripts/04_compare_to_original.R

suppressPackageStartupMessages(library(pheatmap))

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root <- dirname(here)

TOL <- 1e-12
AA20 <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
failures <- character(0)

check <- function(label, passed, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (passed) "PASS" else "FAIL", label,
              if (nzchar(detail)) paste0("  (", detail, ")") else ""))
  if (!passed) failures <<- c(failures, label)
}

perc <- read.csv(file.path(root, "data", "raw", "combined.csv"), stringsAsFactors = FALSE)
perc$ID <- paste0(perc$AA_length, "AA_", perc$position)
rownames(perc) <- perc$ID

# ---- the original call, verbatim -------------------------------------------
perc1_orig <- perc[, c(-1, -2, -23)]
m_orig <- as.matrix(t(perc1_orig))
ph_orig <- pheatmap(
  m_orig,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method        = "average",
  scale                    = "column",
  color                    = colorRampPalette(c("blue", "white", "red"))(255),
  annotation_legend        = TRUE,
  fontsize                 = 24,
  silent                   = TRUE
)

# ---- the refactored call ----------------------------------------------------
m_new <- t(as.matrix(perc[, AA20]))
zscore_cols <- function(x) {
  mu <- colMeans(x); sdv <- apply(x, 2, stats::sd)
  sweep(sweep(x, 2, mu, "-"), 2, sdv, "/")
}
m_new_s <- zscore_cols(m_new)
lim <- max(abs(range(m_new_s)))
breaks_sym <- seq(-lim, lim, length.out = 256)
ph_new <- pheatmap(
  m_new_s,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method        = "average",
  scale                    = "none",
  breaks                   = breaks_sym,
  color                    = colorRampPalette(c("blue", "white", "red"))(255),
  silent                   = TRUE
)

cat("original vs refactored heatmap\n\n")

cat("1. column selection\n")
check("perc[, c(-1,-2,-23)] selects exactly the 20 amino acids",
      identical(colnames(perc1_orig), AA20),
      paste(colnames(perc1_orig), collapse = ""))

cat("\n2. scaled matrix\n")
# replicate pheatmap's internal scaling to compare like with like
scale_rows_ph <- function(x) {
  m <- apply(x, 1, mean, na.rm = TRUE); s <- apply(x, 1, sd, na.rm = TRUE); (x - m) / s
}
m_orig_s <- t(scale_rows_ph(t(m_orig)))
d <- max(abs(m_orig_s - m_new_s))
check("scale='column' equals the explicit z-score", d < TOL, sprintf("max |diff| = %.3g", d))
check("same dimensions", identical(dim(m_orig_s), dim(m_new_s)),
      paste(dim(m_new_s), collapse = " x "))

cat("\n3. dendrogram leaf order\n")
ro_o <- rownames(m_orig)[ph_orig$tree_row$order]
ro_n <- rownames(m_new_s)[ph_new$tree_row$order]
co_o <- colnames(m_orig)[ph_orig$tree_col$order]
co_n <- colnames(m_new_s)[ph_new$tree_col$order]
check("row (amino acid) order identical", identical(ro_o, ro_n))
check("col (position) order identical", identical(co_o, co_n))

cat("\n4. merge heights\n")
dr <- max(abs(ph_orig$tree_row$height - ph_new$tree_row$height))
dc <- max(abs(ph_orig$tree_col$height - ph_new$tree_col$height))
check("row merge heights identical", dr < TOL, sprintf("max |diff| = %.3g", dr))
check("col merge heights identical", dc < TOL, sprintf("max |diff| = %.3g", dc))

cat("\n5. colour breaks\n")
# what the original got implicitly from scale="column"
b_orig <- pheatmap:::generate_breaks(as.vector(m_orig_s), 255, center = TRUE)
d <- max(abs(range(b_orig) - c(-lim, lim)))
check("explicit symmetric breaks match the original's implicit ones",
      d < TOL, sprintf("[%.4f, %.4f]", -lim, lim))
check("white sits at 0", abs(mean(range(breaks_sym))) < TOL)

cat("\nrow order:", paste(ro_n, collapse = " "), "\n")

cat("\n")
if (length(failures)) {
  cat(sprintf("%d CHECK(S) FAILED:\n", length(failures)))
  for (f in failures) cat("  -", f, "\n")
  quit(status = 1)
}
cat("the refactored script reproduces the original figure exactly\n")
cat("(only the rendering differs: annotation tracks, 300 dpi sizing, vector PDF)\n")
