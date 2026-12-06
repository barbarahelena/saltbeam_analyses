# Baseline gene abundance vs change in outcomes — summary heatmap, HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: within each outcome construct, which osmoadaptation genes' baseline
# abundance is associated with more or less favourable change by follow-up — an
# overview of 3_saltgenes_outcome_change_helius.R's per-gene results, mirroring
# 1c's panels for the cross-sectional results.
#
# ONE HEATMAP PER OUTCOME PANEL — BP, glucose, lipids, adiposity — with FDR
# charged across every gene and every outcome inside the panel. See
# scripts/outcome_panels.R. All 13 outcomes appear, the three binary ones
# included, so each panel shows every test its own correction paid for.
#
# Design: reads the already-fitted per-gene results
# (results/1_helius/2_profiling/saltgenes_helius_change/lm_all_results.csv) and does not
# refit anything. One row per gene x outcome —
#   cell colour = sign(beta) * -log10(p)  (direction + strength — the
#                 ANCOVA coefficient on baseline gene abundance; positive
#                 means higher baseline abundance precedes a larger
#                 follow-up value than expected from the baseline value
#                 alone)
#   cell label  = stars from the panel-wise q in 3: * q<0.05, ** q<0.01,
#                 *** q<0.001, and a middle dot where the cell reached
#                 nominal p<0.05 and did not survive the correction
# Genes are ordered by hierarchical clustering of their association profile
# within the panel, same convention as 1c.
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

# Outcome panels, their labels and the per-panel FDR legend.
source("scripts/outcome_panels.R")

# Cohort switch (SALTBEAM_HELIUS_COHORT): this script reads and writes the
# active cohort's result directories.
source("scripts/helius_cohort.R")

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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_change")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD RESULTS
# ══════════════════════════════════════════════════════════════════════════════

# Excluded from the heatmap: opuAC, opuCC, betA are each carried by
# essentially one bacterial phylum in this cohort, so their signal reflects
# that phylum's presence/abundance and not a broadly-shared
# osmoadaptation response; otsA_otsB_fused is a fused ORF call that
# overlaps otsB (both pass the detection filter separately), which raises
# more annotation questions than it answers. The underlying 3 model fits
# and CSVs are untouched — this filter only affects what's plotted here.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")

res <- read.csv2(file.path(out_dir, "lm_all_results.csv"), stringsAsFactors = FALSE) %>%
    as_tibble() %>%
    filter(!gene %in% exclude_genes) %>%
    add_outcome_panel()

# Cap at 8 (p ~ 1e-8): pval is stored rounded to 5 decimals in 3_..., so a
# very strong association could in principle round to exactly 0 and give
# -log10(p) = Inf, which would break both the colour scale and the
# clustering below (same guard as 1c).
signed_logp_cap <- 8

res <- res %>%
    mutate(signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap),
                              -signed_logp_cap))

cat(sprintf("Loaded %d gene x outcome results (%d genes, %d outcomes)\n",
            nrow(res), n_distinct(res$gene), n_distinct(res$outcome)))

cat("\n=== Cells per panel, and how many survive the panel FDR from script 3 ===\n")
print(as.data.frame(res %>%
    group_by(panel) %>%
    summarise(cells = n(),
              nominal = sum(pval < 0.05, na.rm = TRUE),
              q05 = sum(qval < 0.05, na.rm = TRUE), .groups = "drop")),
    row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — ONE HEATMAP PER OUTCOME PANEL
# ══════════════════════════════════════════════════════════════════════════════

build_heatmap <- function(res_panel, panel) {
    if (nrow(res_panel) == 0) {
        cat(sprintf("  %s: no cells, skipped\n", panel))
        return(invisible(NULL))
    }
    prof_mat <- res_panel %>%
        select(gene, outcome, signed_logp) %>%
        pivot_wider(names_from = outcome, values_from = signed_logp) %>%
        column_to_rownames("gene") %>%
        as.matrix()
    prof_mat[is.na(prof_mat)] <- 0
    gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

    res_panel <- res_panel %>%
        mutate(gene = factor(gene, levels = gene_order), outcome = fct_drop(outcome))
    lim   <- max(abs(res_panel$signed_logp), na.rm = TRUE)
    n_out <- n_distinct(res_panel$outcome)

    p <- ggplot(res_panel, aes(x = outcome, y = gene, fill = signed_logp)) +
        geom_tile(colour = "white") +
        panel_sig_layers(4.6) +
        scale_fill_gradientn(
            colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
            na.value = "grey95", name = "sign(β) × -log10(p)"
        ) +
        scale_x_discrete(labels = panel_outcome_labels(panel)) +
        labs(x = "", y = "",
             title = sprintf("Baseline gene abundance vs change in %s — HELIUS",
                             outcome_panel_label(panel)),
             subtitle = panel_fdr_legend(panel, nrow(res_panel))) +
        theme_Publication() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid  = element_blank(),
            legend.key.width = unit(1.2, "cm")
        )

    filename <- sprintf(file.path(out_dir, "heatmap_saltgenes_change_%s.pdf"),
                        outcome_panel_slug(panel))
    ggsave(filename, p,
           width = max(5.5, 1.5 * n_out + 3.4),
           height = 0.3 * length(gene_order) + 3.4,
           limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s\n", filename))
    invisible(p)
}

for (pn in outcome_panel_levels) build_heatmap(res %>% filter(panel == pn), pn)
message(sprintf("\nDone. Results written to %s/", out_dir))
