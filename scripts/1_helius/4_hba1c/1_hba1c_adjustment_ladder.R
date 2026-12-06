# HELIUS — what survives adjustment in the gene vs HbA1c association
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The profiling layer's glucose panel shows a large unadjusted HbA1c signal:
# most of the panel, nearly all in the same direction, many surviving FDR. This
# script asks whether any of it is specific to osmoadaptation genes by walking
# one rung at a time through the explanations that would produce the same
# pattern without any osmoadaptation in it.
#
# The ladder (scripts/1_helius/4_hba1c/hba1c_cohort.R):
#   unadjusted | age/sex | + BMI | + metformin | + genome size | + taxonomy | full
#
# Section 1: The pattern — how many genes, which direction, at both visits
# Section 2: The ladder, per gene, per visit
# Section 3: The control exposure — genome size, not a gene
# Section 4: Panel PC1 — is this one axis counted 26 times
# Section 5: Effective number of tests, and the figure
#
# FDR is per visit per rung across the genes tested, which is the convention
# scripts/outcome_panels.R sets for the glucose panel: HbA1c is one of two
# outcomes in that panel and this script fits only one of them, so the panel
# correction here reduces to a correction across genes.

library(tidyverse)
library(ggsci)

source("scripts/1_helius/4_hba1c/hba1c_cohort.R")

out_dir <- "results/1_helius/4_hba1c/hba1c_adjustment_ladder"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df     <- hba1c_cohort()
ladder <- hba1c_ladder()

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: THE PATTERN
# ══════════════════════════════════════════════════════════════════════════════

per_visit <- map(set_names(visits), ~ hba1c_visit(df, .x))

cat("\n=== Cohort and panel per visit ===\n")
for (v in visits) {
    d <- per_visit[[v]]
    cat(sprintf("%-10s n=%d | genes=%d | HbA1c median %.0f mmol/mol (IQR %.0f-%.0f) | metformin %d | DM %d\n",
                v, nrow(d), length(attr(d, "genes")),
                median(d$HbA1c, na.rm = TRUE),
                quantile(d$HbA1c, 0.25, na.rm = TRUE), quantile(d$HbA1c, 0.75, na.rm = TRUE),
                sum(d$Metformin == "Yes", na.rm = TRUE), sum(d$DM == "Yes", na.rm = TRUE)))
}

genes_both <- reduce(map(per_visit, ~ attr(.x, "genes")), intersect)
cat(sprintf("Genes detected at both visits: %d (%s)\n",
            length(genes_both), paste(genes_both, collapse = ", ")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: THE LADDER
# ══════════════════════════════════════════════════════════════════════════════

res <- map_dfr(visits, function(v) {
    d <- per_visit[[v]]
    map_dfr(names(ladder), function(rung) {
        out <- map_dfr(attr(d, "genes"), ~ fit_rung(d, .x, ladder[[rung]]))
        if (!nrow(out)) return(NULL)
        out %>% mutate(visit = v, model = rung)
    })
}) %>%
    group_by(visit, model) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(model = factor(model, levels = names(ladder)),
           visit = factor(visit, levels = visits),
           sig = case_when(qval < 0.001 ~ "***", qval < 0.01 ~ "**",
                           qval < 0.05 ~ "*", pval < 0.05 ~ "•", TRUE ~ ""))

write.csv2(res %>% arrange(visit, model, pval),
           file.path(out_dir, "adjustment_ladder_all_genes.csv"), row.names = FALSE)

summ <- res %>%
    group_by(visit, model) %>%
    summarise(n_genes = n(), positive = sum(estimate > 0),
              nominal = sum(pval < 0.05), q05 = sum(qval < 0.05),
              min_p = signif(min(pval), 3), .groups = "drop")
write.csv2(summ, file.path(out_dir, "ladder_summary.csv"), row.names = FALSE)

cat("\n=== How many genes survive each rung ===\n")
print(as.data.frame(summ), row.names = FALSE)

cat("\n=== Genes reaching q<0.05 at any rung above unadjusted ===\n")
surv <- res %>% filter(model != "unadjusted", qval < 0.05) %>% arrange(visit, model, pval)
if (nrow(surv)) {
    print(as.data.frame(surv %>% select(visit, model, gene, n, estimate, se, pval, qval)),
          row.names = FALSE, digits = 3)
} else {
    cat("none\n")
}

# The full ladder for whichever genes get furthest, so the attenuation is
# readable gene by gene instead of only in aggregate.
focus <- res %>% filter(model == "age/sex", pval < 0.05) %>%
    distinct(gene) %>% pull(gene)
cat(sprintf("\n=== Rung-by-rung attenuation for the %d genes nominal at age/sex ===\n",
            length(focus)))
if (length(focus)) {
    print(as.data.frame(res %>% filter(gene %in% focus) %>%
        mutate(cell = sprintf("%+.2f (p=%.3f)%s", estimate, pval, sig)) %>%
        select(visit, gene, model, cell) %>%
        pivot_wider(names_from = model, values_from = cell)), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: THE CONTROL EXPOSURE
# ══════════════════════════════════════════════════════════════════════════════
# NO GENE IN THIS PANEL IS A CONTROL. galE was used as one here on the reading
# that it is housekeeping; it is in the panel because the galE/murB/mazG
# combination is reported to induce osmoadaptation, which makes it an exposure
# with a hypothesised role. It is now reported as an ordinary panel gene,
# alongside its two partners.
#
# The control is a quantity instead: community average genome size. A family's
# RPM is copies per cell over reads per cell, so a community that shifts toward
# larger genomes dilutes every family at once. If AGS tracks HbA1c as well as
# the panel does, the panel is measuring genome size.

gm_genes <- intersect(galE_murB_mazG, unique(res$gene))
cat(sprintf("\ngalE/murB/mazG families present in the read panel: %s\n",
            if (length(gm_genes)) paste(gm_genes, collapse = ", ") else "none"))
gm <- res %>% filter(gene %in% gm_genes)
write.csv2(gm, file.path(out_dir, "galE_murB_mazG_ladder.csv"), row.names = FALSE)
cat("=== The galE/murB/mazG families, as panel genes ===\n")
print(as.data.frame(gm %>% select(visit, model, gene, n, estimate, se, pval, qval)),
      row.names = FALSE, digits = 3)

ctrl <- map_dfr(visits, function(v) {
    d <- per_visit[[v]]
    map_dfr(c("log_ags", "mean_completeness", "mean_genome_size", "n_bins_hq"),
            function(cv) {
        map_dfr(names(ladder), function(rung) {
            covs <- setdiff(ladder[[rung]], cv)
            dd <- d %>% select(y = HbA1c, x = all_of(cv), any_of(covs)) %>% drop_na()
            if (nrow(dd) < 30) return(NULL)
            fit <- lm(reformulate(c("x", intersect(covs, names(dd))), "y"), data = dd)
            ct <- summary(fit)$coefficients["x", ]
            tibble(visit = v, control = cv, model = rung, n = nrow(dd),
                   estimate = ct[[1]], se = ct[[2]], pval = ct[[4]])
        })
    })
})
write.csv2(ctrl, file.path(out_dir, "genome_size_control.csv"), row.names = FALSE)
cat("\n=== Genome size and assembly quality as the exposure, across the ladder ===\n")
print(as.data.frame(ctrl %>% select(visit, control, model, n, estimate, se, pval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: PANEL PC1
# ══════════════════════════════════════════════════════════════════════════════
# If the panel moves as one axis, PC1 carries whatever the individual genes
# carry and the 26 tests are one test.
#
# prcomp returns an eigenvector whose sign is arbitrary, and it comes out
# opposite at the two visits here, which would show up as the association
# flipping direction between them. PC1 is therefore oriented so that most
# loadings are positive, making it "more of the panel" at both visits and the
# two coefficients comparable.

pc_res <- map_dfr(visits, function(v) {
    d  <- per_visit[[v]]
    g  <- attr(d, "genes")
    m  <- as.matrix(d[paste0("log_", g)])
    pca <- prcomp(m, center = TRUE, scale. = TRUE)
    orient <- if (mean(pca$rotation[, 1]) < 0) -1 else 1
    d$log_PC1 <- orient * pca$x[, 1]
    load <- tibble(visit = v, gene = g, loading = orient * pca$rotation[, 1])
    write.csv2(load, file.path(out_dir, sprintf("pc1_loadings_%s.csv",
                                                str_replace(v, "-", ""))),
               row.names = FALSE)
    cat(sprintf("\n[%s] PC1 explains %.1f%% of panel variance; %d of %d loadings positive\n",
                v, 100 * pca$sdev[1]^2 / sum(pca$sdev^2),
                sum(load$loading > 0), nrow(load)))
    map_dfr(names(ladder), function(rung) {
        r <- fit_rung(d, "PC1", ladder[[rung]])
        if (is.null(r)) return(NULL)
        r %>% mutate(visit = v, model = rung)
    })
})
write.csv2(pc_res, file.path(out_dir, "panel_pc1_vs_hba1c.csv"), row.names = FALSE)
cat("\n=== Panel PC1 vs HbA1c across the ladder ===\n")
print(as.data.frame(pc_res %>% select(visit, model, n, estimate, se, pval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: EFFECTIVE TESTS AND THE FIGURE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== Collinearity of the panel ===\n")
for (v in visits) {
    d <- per_visit[[v]]
    m <- as.matrix(d[paste0("log_", attr(d, "genes"))])
    cm <- cor(m)
    cat(sprintf("%-10s %d genes | mean |r| = %.3f | effective independent tests = %.2f\n",
                v, ncol(m), mean(abs(cm[upper.tri(cm)])), meff(m)))
    write.csv2(round(cm, 4), file.path(out_dir, sprintf("gene_correlations_%s.csv",
                                                        str_replace(v, "-", ""))))
}

plot_df <- res %>%
    mutate(gene = fct_reorder(gene, estimate, .fun = median)) %>%
    group_by(visit, model) %>%
    mutate(z = estimate / se) %>%
    ungroup()

p <- ggplot(plot_df, aes(x = model, y = gene, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    # Asterisks and the dot do not share a baseline, so they are drawn as two
    # layers with their own vertical nudge, the same convention
    # scripts/outcome_panels.R uses for the profiling-layer heatmaps.
    geom_text(aes(label = if_else(sig == "•", "", sig)),
              size = 4.6, fontface = "bold", vjust = 0.78, na.rm = TRUE) +
    geom_text(aes(label = if_else(sig == "•", "•", "")),
              size = 4.0, vjust = 0.5, na.rm = TRUE) +
    facet_wrap(~ visit) +
    scale_fill_gradient2(low = "#2E6DA8", mid = "white", high = "#C0392B",
                         midpoint = 0, name = "z (estimate / SE)") +
    guides(fill = guide_colourbar(barwidth = 14, barheight = 0.6,
                                  title.position = "top", title.hjust = 0.5)) +
    labs(x = NULL, y = NULL,
         title = "Gene vs HbA1c, one rung of adjustment at a time",
         subtitle = paste("FDR within visit and rung across the genes tested:",
                          "* q<0.05   ** q<0.01   *** q<0.001   dot = nominal p<0.05 only")) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1),
          legend.key.size = unit(0.5, "cm"))

ggsave(file.path(out_dir, "heatmap_hba1c_adjustment_ladder.pdf"), p,
       width = 10, height = 7.5)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
