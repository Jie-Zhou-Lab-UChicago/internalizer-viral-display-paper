## =============================================================================
## Phage-on-beads vs phage-on-cell vs viral-on-cell VHHs: developability comparison + Prism export
## Input : ../results/analysis.csv  (master table from R/run_master_pipeline.R)
## Output: per-metric histograms, Prism-ready bin tables, and a stats summary CSV
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(effectsize)
})

IN   <- "results/analysis.csv"
OUT  <- "results"
NBIN <- 50
GROUPS <- c("Ab_phage", "Ab_phageONcell", "Ab_viral")   # ID prefix: phage on beads / phage on cell / viral on cell
PAIRS  <- list(c("Ab_phage", "Ab_viral"), c("Ab_phageONcell", "Ab_viral"), c("Ab_phage", "Ab_phageONcell"))
pal    <- c(Ab_phage = "#4c78a8", Ab_phageONcell = "#59a14f", Ab_viral = "#d1495b")
METRICS <- c(psh_15_ww = "Patches of surface hydrophobicity (Wimley-White)",
             psh_15_em = "Patches of surface hydrophobicity (Eisenberg-McLachlan)",
             psh_15_kd = "Patches of surface hydrophobicity (Kyte-Doolittle, TAP)",
             ppc       = "Patches of positive charge (PPC)",
             pnc       = "Patches of negative charge (PNC)")

d <- read.csv(IN, stringsAsFactors = FALSE)
d$group <- factor(sub("_[0-9]+$", "", d$ID), levels = GROUPS)   # strip trailing index

summary_rows <- list()
for (m in names(METRICS)) {
  if (!m %in% names(d)) next
  sub <- d[, c(m, "group")]; colnames(sub)[1] <- "value"
  sub <- sub[is.finite(sub$value) & !is.na(sub$group), ]

  ## --- overlaid histogram ---
  p <- ggplot(sub, aes(value, fill = group, color = group)) +
    geom_histogram(alpha = 0.4, bins = NBIN, position = "identity") +
    scale_fill_manual(values = pal) + scale_color_manual(values = pal) +
    labs(x = METRICS[[m]], y = "Count", title = paste0(m, ": phage / phage-on-cell / viral")) +
    theme_minimal()
  ggsave(file.path(OUT, paste0("hist_", m, ".pdf")), p, width = 6, height = 4)

  ## --- common-break bin table for Prism ---
  brks <- seq(min(sub$value), max(sub$value), length.out = NBIN + 1)
  wide <- sub %>%
    mutate(bin = cut(value, breaks = brks, include.lowest = TRUE, right = FALSE)) %>%
    group_by(group, bin) %>% summarise(count = n(), .groups = "drop") %>%
    mutate(bin_mid = (as.numeric(sub("\\[([^,]*),.*", "\\1", bin)) +
                      as.numeric(sub("[^,]*,([^]]*)[])]", "\\1", bin))) / 2) %>%
    select(group, bin_mid, count) %>%
    pivot_wider(names_from = group, values_from = count, values_fill = 0) %>%
    arrange(bin_mid) %>%
    select(bin_mid, Ab_viral, Ab_phage, Ab_phageONcell)
  write.csv(wide, file.path(OUT, paste0(m, "_histogram_bins.csv")), row.names = FALSE)

  ## --- statistics: Kruskal-Wallis across groups + pairwise KS / Wilcoxon / Welch t / Cohen's d ---
  kw <- kruskal.test(value ~ group, data = sub)
  rows <- lapply(PAIRS, function(pr) {
    a <- sub$value[sub$group == pr[1]]; b <- sub$value[sub$group == pr[2]]
    ks <- ks.test(a, b); wx <- wilcox.test(a, b); tt <- t.test(a, b); cd <- effectsize::cohens_d(a, b)
    data.frame(metric = m, group_A = pr[1], group_B = pr[2], n_A = length(a), n_B = length(b),
      mean_A = round(mean(a), 3), mean_B = round(mean(b), 3),
      KS_D = round(unname(ks$statistic), 3), KS_p = signif(ks$p.value, 3),
      Wilcoxon_W = unname(wx$statistic), Wilcoxon_p = signif(wx$p.value, 3),
      t = round(unname(tt$statistic), 3), t_p = signif(tt$p.value, 3),
      cohens_d = round(cd$Cohens_d, 3), d_CI_low = round(cd$CI_low, 3), d_CI_high = round(cd$CI_high, 3))
  })
  rows <- do.call(rbind, rows)
  rows$Wilcoxon_p_holm <- signif(p.adjust(rows$Wilcoxon_p, method = "holm"), 3)   # across the 3 pairs
  rows$KruskalWallis_p <- signif(kw$p.value, 3)
  summary_rows[[m]] <- rows
}
stats_tbl <- do.call(rbind, summary_rows); rownames(stats_tbl) <- NULL
write.csv(stats_tbl, file.path(OUT, "phage_vs_viral_stats_summary.csv"), row.names = FALSE)
print(stats_tbl)
