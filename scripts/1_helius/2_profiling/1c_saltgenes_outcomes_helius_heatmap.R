# Osmoadaptation gene x outcome associations — summary heatmap, HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: across all 13 outcomes and both visits, which osmoadaptation
# genes show a consistent, directional association with BP / cardiometabolic
# outcomes — a single overview of the per-gene results from 1a (baseline)
# and 1b (follow-up), rather than paging through 13 outcome-level CSVs x 2
# visits.
#
# Design: reads the already-fitted per-gene results
# (results/1_helius/saltgenes_helius_{baseline,followup}/lm_all_results.csv)
# rather than refitting models — this script is a summary view of 1a/1b, not
# a new analysis. One row per gene x outcome x timepoint x model —
#   cell colour = sign(beta) * -log10(p)  (direction + strength, on one scale
#                 for both lm and glm terms, since sign(beta) means the same
#                 thing in both: higher gene abundance -> higher/more-likely
#                 outcome)
#   cell label  = significance stars from 1a/1b (p<0.05 / 0.01 / 0.001)
# Two heatmaps are produced, one per model: adjusted (y ~ x + Age)
# and unadjusted (y ~ x). Comparing the two shows how much of
# the baseline-vs-follow-up pattern in the adjusted heatmap survives without
# covariate adjustment. Each heatmap gets its own gene ordering (hierarchical
# clustering of that model's association profile), since adjustment can
# change which genes group together.
#
# CVD is excluded (see 1a/1b) — too few cases to power a per-gene test.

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

dir.create("results/1_helius/saltgenes_helius", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD 1a / 1b RESULTS (BOTH MODELS)
# ══════════════════════════════════════════════════════════════════════════════

res <- bind_rows(
    read.csv2("results/1_helius/saltgenes_helius_baseline/lm_all_results.csv", stringsAsFactors = FALSE) %>%
        as_tibble() %>% mutate(timepoint = "baseline"),
    read.csv2("results/1_helius/saltgenes_helius_followup/lm_all_results.csv", stringsAsFactors = FALSE) %>%
        as_tibble() %>% mutate(timepoint = "follow-up")
)

# Excluded from the heatmap: opuAC, opuCC, betA are each carried by
# essentially one bacterial phylum in this cohort, so their signal reflects
# that phylum's presence/abundance rather than a broadly-shared
# osmoadaptation response; otsA_otsB_fused is a fused ORF call that
# overlaps otsB (both pass the detection filter separately), which raises
# more annotation questions than it answers. The underlying 1a/1b model fits
# and CSVs are untouched — this filter only affects what's plotted here.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")
res <- res %>% filter(!gene %in% exclude_genes)

outcome_labels <- c(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR",
    HbA1c = "HbA1c", TC = "Total chol.", HDL = "HDL", LDL = "LDL", Trig = "Triglycerides",
    HT_BPMed = "Hypertension", MetSyn = "Metabolic syndrome", DM = "Diabetes"
)

# signed_logp is capped at 8 (p ~ 1e-8): 1a/1b store pval rounded to 5
# decimals, so a handful of very strong unadjusted associations (e.g. HbA1c,
# confounded by age/ethnicity before adjustment) round to exactly 0, which
# would otherwise give -log10(p) = Inf and break both the colour scale and
# the clustering below.
signed_logp_cap <- 8

res <- res %>%
    mutate(
        outcome     = factor(outcome, levels = names(outcome_labels)),
        timepoint   = factor(timepoint, levels = c("baseline", "follow-up")),
        model       = factor(model, levels = c("adjusted", "unadjusted")),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

cat(sprintf("Loaded %d gene x outcome x timepoint x model results (%d genes, %d outcomes)\n",
            nrow(res), n_distinct(res$gene), n_distinct(res$outcome)))

write.csv2(res %>% select(gene, outcome, timepoint, model, n, estimate, pval, qval, sig, signed_logp) %>%
               arrange(model, gene, outcome, timepoint),
           "results/1_helius/saltgenes_helius/heatmap_saltgenes_outcomes_data.csv", row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HEATMAP (one per model)
# ══════════════════════════════════════════════════════════════════════════════
# Gene order (rows) is derived separately per model, by hierarchical
# clustering of that model's association profile across outcome x timepoint
# cells (missing cells treated as "no association", 0, for clustering only —
# they stay blank in the plotted heatmap).

build_heatmap <- function(res_model, model_name, file_suffix, subtitle) {
    prof_mat <- res_model %>%
        mutate(col = paste(outcome, timepoint, sep = "__")) %>%
        select(gene, col, signed_logp) %>%
        pivot_wider(names_from = col, values_from = signed_logp) %>%
        column_to_rownames("gene") %>%
        as.matrix()
    prof_mat[is.na(prof_mat)] <- 0
    gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

    res_model <- res_model %>% mutate(gene = factor(gene, levels = gene_order))
    lim <- max(abs(res_model$signed_logp), na.rm = TRUE)

    p <- ggplot(res_model, aes(x = outcome, y = gene, fill = signed_logp)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sig), size = 2.8, vjust = 0.75, na.rm = TRUE) +
        scale_fill_gradientn(
            colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
            na.value = "grey95", name = "sign(β) × -log10(p)"
        ) +
        scale_x_discrete(labels = outcome_labels) +
        facet_grid(~ timepoint) +
        labs(x = "", y = "",
             title = sprintf("Osmoadaptation gene x outcome associations — HELIUS (%s)", model_name),
             subtitle = subtitle) +
        theme_Publication() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid  = element_blank(),
            legend.key.width = unit(1.2, "cm")
        )

    filename <- sprintf("results/1_helius/saltgenes_helius/heatmap_saltgenes_outcomes%s.pdf", file_suffix)
    ggsave(filename, p, width = 11, height = 0.3 * length(gene_order) + 3, limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s\n", filename))
    invisible(p)
}

stars_legend <- "* p<0.05   ** p<0.01   *** p<0.001"

build_heatmap(res %>% filter(model == "adjusted"), "adjusted", "", stars_legend)
build_heatmap(res %>% filter(model == "unadjusted"), "unadjusted", "_unadjusted", stars_legend)

message("\nDone. Results written to results/1_helius/saltgenes_helius/")
