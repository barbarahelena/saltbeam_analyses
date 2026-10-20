# Baseline gene abundance vs change in outcomes — summary heatmap, HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: across the 10 continuous outcomes, which osmoadaptation genes'
# baseline abundance is associated with more/less favourable change by
# follow-up — a single overview of
# 3_saltgenes_outcome_change_helius.R's per-gene results, mirroring 1c's
# heatmap for the cross-sectional results.
#
# Design: reads the already-fitted per-gene results
# (results/1_helius/saltgenes_helius_change/lm_all_results.csv) rather
# than refitting models — this script is a summary view of 3, not a new
# analysis. One row per gene x outcome —
#   cell colour = sign(beta) * -log10(p)  (direction + strength — the
#                 ANCOVA coefficient on baseline gene abundance; positive
#                 means higher baseline abundance precedes a larger
#                 follow-up value than expected from the baseline value
#                 alone)
#   cell label  = significance stars from 3 (p<0.05 / 0.01 / 0.001)
# Genes are ordered by hierarchical clustering of their association profile
# across outcomes, same convention as 1c.
#
# No baseline/follow-up facet here — unlike 1c, this is a single
# prospective model per gene x outcome, not two cross-sectional snapshots.
#
# The binary incident-disease outcomes (HT_BPMed, MetSyn, DM) are excluded
# from this heatmap: each one is fit on a different, outcome-specific
# subsample (only participants free of that condition at baseline), so
# their p-values/estimates aren't on the same footing as the continuous
# ANCOVA cells sharing one grid — see lm_all_results.csv directly (or
# lm_HT_BP.csv / lm_MetSyn.csv / lm_DM.csv) for those results. CVD is
# excluded throughout (see 3) — too few cases to power a per-gene test.

library(tidyverse)
library(ggthemes)
library(ggsci)

# ── Theme ──────────────────────────────────────────────────────────────────────
theme_Publication <- function(base_size = 14, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.8), hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.7)),
            text             = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background  = element_rect(colour = NA, fill = NA),
            panel.border     = element_rect(colour = NA),
            axis.title       = element_text(face = "bold", size = rel(0.8)),
            axis.title.y     = element_text(angle = 90, vjust = 2),
            axis.title.x     = element_text(vjust = -0.2),
            axis.text        = element_text(),
            axis.line        = element_line(colour = "black"),
            axis.ticks       = element_line(),
            panel.grid.major = element_line(colour = "#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key       = element_rect(colour = NA),
            legend.position  = "bottom",
            legend.key.size  = unit(0.2, "cm"),
            legend.spacing   = unit(0, "cm"),
            plot.margin      = unit(c(10, 5, 5, 5), "mm"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

dir.create("results/1_helius/saltgenes_helius_change", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD RESULTS
# ══════════════════════════════════════════════════════════════════════════════

outcome_labels <- c(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR",
    HbA1c = "HbA1c", TC = "Total chol.", HDL = "HDL", LDL = "LDL", Trig = "Triglycerides"
)

# Excluded from the heatmap: opuAC, opuCC, betA are each carried by
# essentially one bacterial phylum in this cohort, so their signal reflects
# that phylum's presence/abundance rather than a broadly-shared
# osmoadaptation response; otsA_otsB_fused is a fused ORF call that
# overlaps otsB (both pass the detection filter separately), which raises
# more annotation questions than it answers. The underlying 3 model fits
# and CSVs are untouched — this filter only affects what's plotted here.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")

res <- read.csv2("results/1_helius/saltgenes_helius_change/lm_all_results.csv", stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    filter(outcome %in% names(outcome_labels), !gene %in% exclude_genes)

# Cap at 8 (p ~ 1e-8): pval is stored rounded to 5 decimals in 3_..., so a
# very strong association could in principle round to exactly 0 and give
# -log10(p) = Inf, which would break both the colour scale and the
# clustering below (same guard as 1c).
signed_logp_cap <- 8

res <- res %>%
    mutate(
        outcome     = factor(outcome, levels = names(outcome_labels)),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

cat(sprintf("Loaded %d gene x outcome results (%d genes, %d outcomes)\n",
            nrow(res), n_distinct(res$gene), n_distinct(res$outcome)))

# ── Order genes by hierarchical clustering of their association profile ───────
prof_mat <- res %>%
    select(gene, outcome, signed_logp) %>%
    pivot_wider(names_from = outcome, values_from = signed_logp) %>%
    column_to_rownames("gene") %>%
    as.matrix()
prof_mat[is.na(prof_mat)] <- 0
gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

res <- res %>% mutate(gene = factor(gene, levels = gene_order))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HEATMAP
# ══════════════════════════════════════════════════════════════════════════════

lim <- max(abs(res$signed_logp), na.rm = TRUE)

p <- ggplot(res, aes(x = outcome, y = gene, fill = signed_logp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sig), size = 2.8, vjust = 0.75, na.rm = TRUE) +
    scale_fill_gradientn(
        colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
        na.value = "grey95", name = "sign(β) × -log10(p)"
    ) +
    scale_x_discrete(labels = outcome_labels) +
    labs(x = "", y = "",
         title = "Baseline gene abundance vs change in outcomes — HELIUS",
         subtitle = "* p<0.05   ** p<0.01   *** p<0.001") +
    theme_Publication() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid  = element_blank(),
        legend.key.width = unit(1.2, "cm")
    )

ggsave("results/1_helius/saltgenes_helius_change/heatmap_saltgenes_outcome_change.pdf", p,
       width = 7.5, height = 0.3 * length(gene_order) + 3, limitsize = FALSE, device = cairo_pdf)

cat("Saved: results/1_helius/saltgenes_helius_change/heatmap_saltgenes_outcome_change.pdf\n")
message("\nDone. Results written to results/1_helius/saltgenes_helius_change/")
