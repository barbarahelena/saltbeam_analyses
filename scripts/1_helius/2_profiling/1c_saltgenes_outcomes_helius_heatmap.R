# Osmoadaptation gene x outcome associations — summary heatmap, HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: within each outcome construct, which osmoadaptation genes show a
# consistent, directional association across both visits — a summary of the
# per-gene results from 1a (baseline) and 1b (follow-up) in place of paging
# through 13 outcome-level CSVs x 2 visits.
#
# ONE HEATMAP PER OUTCOME PANEL. The 13 outcomes are four constructs — BP,
# glucose, lipids, adiposity — and putting all 13 in one grid made the figure
# look like 13 independent questions when SBP/DBP/MAP correlate above 0.9 and
# TC/LDL at 0.965. Each panel now gets its own figure, with FDR charged across
# every gene and every outcome inside it. See scripts/outcome_panels.R.
#
# Eight figures: four panels x two models (adjusted y ~ x + Age + Sex,
# unadjusted y ~ x). Comparing the two shows how much of the pattern is
# covariate structure.
#
# Design: reads the already-fitted per-gene results
# (results/1_helius/2_profiling/saltgenes_helius_{baseline,followup}/lm_all_results.csv)
# and does not refit anything. One row per gene x outcome x timepoint x model —
#   cell colour = sign(beta) * -log10(p)  (direction + strength, on one scale
#                 for both lm and glm terms, since sign(beta) means the same
#                 thing in both: higher gene abundance -> higher/more-likely
#                 outcome)
#   cell label  = stars from the panel-wise q in 1a/1b: * q<0.05, ** q<0.01,
#                 *** q<0.001, and a middle dot where the cell reached nominal
#                 p<0.05 and did not survive the correction
#
# The two visits were corrected separately, each inside its own panel, because
# they are two independently fitted samples. Pooling them would double every
# family and blur the thing these figures exist to show: whether a hit at
# baseline is still there at the second visit.
#
# Each figure gets its own gene ordering (hierarchical clustering of that
# panel-and-model's association profile), since adjustment and construct both
# change which genes group together.
#
# CVD is excluded (see 1a/1b) — too few cases to power a per-gene test.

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

# The two visits' per-cohort result directories, written by 1a and 1b.
in_baseline <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_baseline")
in_followup <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_followup")
out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD 1a / 1b RESULTS (BOTH MODELS)
# ══════════════════════════════════════════════════════════════════════════════

res <- bind_rows(
    read.csv2(file.path(in_baseline, "lm_all_results.csv"), stringsAsFactors = FALSE) %>%
        as_tibble() %>% mutate(timepoint = "baseline"),
    read.csv2(file.path(in_followup, "lm_all_results.csv"), stringsAsFactors = FALSE) %>%
        as_tibble() %>% mutate(timepoint = "follow-up")
)

# Excluded from the heatmap: opuAC, opuCC, betA are each carried by
# essentially one bacterial phylum in this cohort, so their signal reflects
# that phylum's presence/abundance and not a broadly-shared
# osmoadaptation response; otsA_otsB_fused is a fused ORF call that
# overlaps otsB (both pass the detection filter separately), which raises
# more annotation questions than it answers. The underlying 1a/1b model fits
# and CSVs are untouched — this filter only affects what's plotted here.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")
res <- res %>% filter(!gene %in% exclude_genes)

# signed_logp is capped at 8 (p ~ 1e-8): 1a/1b store pval rounded to 5
# decimals, so a handful of very strong unadjusted associations (e.g. HbA1c,
# confounded by age/ethnicity before adjustment) round to exactly 0, which
# would otherwise give -log10(p) = Inf and break both the colour scale and
# the clustering below.
signed_logp_cap <- 8

res <- res %>%
    add_outcome_panel() %>%
    mutate(
        timepoint   = factor(timepoint, levels = c("baseline", "follow-up")),
        model       = factor(model, levels = c("adjusted", "unadjusted")),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

cat(sprintf("Loaded %d gene x outcome x timepoint x model results (%d genes, %d outcomes)\n",
            nrow(res), n_distinct(res$gene), n_distinct(res$outcome)))

cat("\n=== Cells per panel, and how many survive the panel FDR from 1a/1b ===\n")
print(as.data.frame(res %>%
    group_by(panel, model, timepoint) %>%
    summarise(cells = n(),
              nominal = sum(pval < 0.05, na.rm = TRUE),
              q05 = sum(qval < 0.05, na.rm = TRUE), .groups = "drop")),
    row.names = FALSE)

write.csv2(res %>% select(panel, gene, outcome, timepoint, model, n, estimate,
                          pval, qval, sig, signed_logp) %>%
               arrange(panel, model, gene, outcome, timepoint),
           file.path(out_dir, "heatmap_saltgenes_outcomes_data.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HEATMAP (one per model)
# ══════════════════════════════════════════════════════════════════════════════
# Gene order (rows) is derived separately per model, by hierarchical
# clustering of that model's association profile across outcome x timepoint
# cells (missing cells treated as "no association", 0, for clustering only —
# they stay blank in the plotted heatmap).

build_heatmap <- function(res_cell, panel, model_name) {
    if (nrow(res_cell) == 0) {
        cat(sprintf("  %s / %s: no cells, skipped\n", panel, model_name))
        return(invisible(NULL))
    }
    prof_mat <- res_cell %>%
        mutate(col = paste(outcome, timepoint, sep = "__")) %>%
        select(gene, col, signed_logp) %>%
        pivot_wider(names_from = col, values_from = signed_logp) %>%
        column_to_rownames("gene") %>%
        as.matrix()
    prof_mat[is.na(prof_mat)] <- 0
    gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

    res_cell <- res_cell %>%
        mutate(gene = factor(gene, levels = gene_order),
               outcome = fct_drop(outcome))
    lim <- max(abs(res_cell$signed_logp), na.rm = TRUE)
    n_out <- n_distinct(res_cell$outcome)

    p <- ggplot(res_cell, aes(x = outcome, y = gene, fill = signed_logp)) +
        geom_tile(colour = "white") +
        panel_sig_layers(4.6) +
        scale_fill_gradientn(
            colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
            na.value = "grey95", name = "sign(β) × -log10(p)"
        ) +
        scale_x_discrete(labels = panel_outcome_labels(panel)) +
        facet_grid(~ timepoint) +
        labs(x = "", y = "",
             title = sprintf("Osmoadaptation genes vs %s — HELIUS (%s)",
                             outcome_panel_label(panel), model_name),
             subtitle = panel_fdr_legend(panel, nrow(res_cell) / 2)) +
        theme_Publication() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid  = element_blank(),
            legend.key.width = unit(1.2, "cm")
        )

    filename <- sprintf(file.path(out_dir, "heatmap_saltgenes_%s%s.pdf"),
                        outcome_panel_slug(panel),
                        if (model_name == "adjusted") "" else "_unadjusted")
    ggsave(filename, p,
           width = max(5.5, 1.3 * n_out * 2 + 2.6),
           height = 0.3 * length(gene_order) + 3.4,
           limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s\n", filename))
    invisible(p)
}

for (pn in outcome_panel_levels) {
    for (m in c("adjusted", "unadjusted")) {
        build_heatmap(res %>% filter(panel == pn, model == m), pn, m)
    }
}

message(sprintf("\nDone. Results written to %s/", out_dir))
