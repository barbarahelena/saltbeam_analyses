# HELIUS — specification curve for the gene vs HbA1c association
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Scripts 1 and 2 each pick one path through the analytic choices. This script
# fits the same association under every defensible combination of them and
# reports the distribution, so the question becomes how much the answer depends
# on what was picked. It is the counterpart of
# 3_osmorich/11_specification_curve.R for this outcome.
#
# Varied here:
#   visit              baseline | follow-up
#   covariates         age+sex | +BMI | +metformin | +genome size | +taxonomy | full
#   subsample          all | metformin excluded | diabetes excluded | HbA1c<48
#   outcome scale      HbA1c | log10(HbA1c)
#   detection floor    5% | 10% | 20% of the visit's samples
#   exposure           each gene in the panel, plus the oriented panel PC1
#
# A gene that is nominally significant in a few corners of a grid this size is
# what a true null looks like once the choices are counted. The quantity to read
# is the share of specifications, not the smallest p.
#
# Section 1: The grid
# Section 2: Fit everything
# Section 3: Per-gene and per-choice summaries, and the curve

library(tidyverse)
library(ggsci)

source("scripts/1_helius/4_hba1c/hba1c_cohort.R")

out_dir <- "results/1_helius/4_hba1c/hba1c_specification_curve"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df <- hba1c_cohort()

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: THE GRID
# ══════════════════════════════════════════════════════════════════════════════

cov_sets <- list(
    `age+sex`       = base_covars,
    `+BMI`          = c(base_covars, "BMI"),
    `+metformin`    = c(base_covars, "BMI", "Metformin"),
    `+genome size`  = c(base_covars, "BMI", "log_ags", "mean_genome_size",
                        "mean_completeness", "n_bins_hq"),
    `+taxonomy`     = c(base_covars, "BMI", "log_ent", "richness"),
    `full`          = c(base_covars, "BMI", "Metformin", "log_ags",
                        "mean_genome_size", "mean_completeness",
                        "n_bins_hq", "log_ent", "richness")
)
subsamples <- list(
    `all`                = function(d) d,
    `metformin excluded` = function(d) d %>% filter(Metformin != "Yes"),
    `diabetes excluded`  = function(d) d %>% filter(DM != "Yes"),
    `HbA1c < 48`         = function(d) d %>% filter(HbA1c < 48)
)
floors <- c(0.05, 0.10, 0.20)

# One log-transformed matrix per (visit, floor), built once and reused across
# the covariate, subsample and scale choices.
visit_data <- map(set_names(visits), function(v) {
    map(set_names(as.character(floors)), ~ hba1c_visit(df, v, floor = as.numeric(.x)))
})
for (v in visits) for (fl in as.character(floors)) {
    cat(sprintf("%-10s floor %s: %d genes\n", v, fl,
                length(attr(visit_data[[v]][[fl]], "genes"))))
}

grid <- expand_grid(
    visit     = visits,
    covars    = names(cov_sets),
    subsample = names(subsamples),
    scale     = c("HbA1c", "log10(HbA1c)"),
    floor     = floors
)
cat(sprintf("Specification cells: %d (x the genes passing each floor)\n", nrow(grid)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: FIT EVERYTHING
# ══════════════════════════════════════════════════════════════════════════════

fit_cell <- function(visit, covars, subsample, scale, floor) {
    d <- visit_data[[visit]][[as.character(floor)]]
    genes <- attr(d, "genes")
    d <- subsamples[[subsample]](d)

    # PC1 is recomputed inside the cell, on the genes and people that cell uses,
    # and oriented so most loadings are positive; an axis defined on the whole
    # cohort would leak information across subsamples.
    m <- as.matrix(d[paste0("log_", genes)])
    pca <- prcomp(m, center = TRUE, scale. = TRUE)
    orient <- if (mean(pca$rotation[, 1]) < 0) -1 else 1
    d$log_PC1 <- orient * pca$x[, 1]

    if (scale == "log10(HbA1c)") d <- d %>% mutate(HbA1c = log10(HbA1c))

    cv <- cov_sets[[covars]]
    map_dfr(c(genes, "PC1"), function(g) {
        r <- fit_rung(d, g, cv)
        if (is.null(r)) return(NULL)
        r
    })
}

specs <- grid %>%
    mutate(res = pmap(grid, fit_cell)) %>%
    unnest(res) %>%
    mutate(z = estimate / se)

write.csv2(specs, file.path(out_dir, "specification_curve.csv"), row.names = FALSE)
cat(sprintf("Fitted: %d specifications\n", nrow(specs)))

# Cells that cannot exist, reported so a covariate set with half the rows of
# another is not read as a result: metformin is prescribed for diabetes, so the
# metformin term has one level in both the metformin-excluded and the
# diabetes-excluded subsamples and those cells drop.
missing <- grid %>%
    anti_join(specs %>% distinct(visit, covars, subsample, scale, floor),
              by = c("visit", "covars", "subsample", "scale", "floor"))
if (nrow(missing)) {
    cat("\nSpecification cells with no fittable model:\n")
    print(as.data.frame(missing %>% count(covars, subsample)), row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: SUMMARIES AND THE CURVE
# ══════════════════════════════════════════════════════════════════════════════

# The panel axis is read separately from the genes. galE is NOT separated out
# any more: it is a panel gene like the rest, since the galE/murB/mazG
# combination is in the panel for its reported osmoadaptation role.
special <- c("PC1")

overall <- specs %>% filter(!gene %in% special) %>%
    summarise(n_spec = n(), pct_positive = 100 * mean(z > 0),
              pct_nominal = 100 * mean(pval < 0.05),
              pct_nominal_pos = 100 * mean(pval < 0.05 & z > 0),
              min_p = signif(min(pval), 3))
write.csv2(overall, file.path(out_dir, "curve_summary.csv"), row.names = FALSE)
cat("\n=== Across every gene and every specification ===\n")
print(as.data.frame(overall), row.names = FALSE)

by_gene <- specs %>% group_by(gene) %>%
    summarise(n_spec = n(), median_z = median(z),
              pct_nominal = 100 * mean(pval < 0.05),
              min_p = signif(min(pval), 3), .groups = "drop") %>%
    arrange(desc(pct_nominal))
write.csv2(by_gene, file.path(out_dir, "by_gene.csv"), row.names = FALSE)
cat("\n=== Share of specifications nominally significant, per exposure ===\n")
print(as.data.frame(by_gene), row.names = FALSE, digits = 3)

cat("\n=== Which choice moves the answer ===\n")
for (v in c("visit", "covars", "subsample", "scale", "floor")) {
    cat(sprintf("  %s:\n", v))
    print(as.data.frame(specs %>% filter(!gene %in% special) %>%
        group_by(level = .data[[v]]) %>%
        summarise(n = n(), median_z = round(median(z), 2),
                  pct_nominal = round(100 * mean(pval < 0.05), 1), .groups = "drop")),
        row.names = FALSE)
}

# The exposure with the largest share of nominal hits, broken down by choice:
# a signal present across the grid looks different from one living in one corner.
lead <- by_gene %>% filter(!gene %in% special) %>% slice_max(pct_nominal, n = 1,
                                                             with_ties = FALSE) %>% pull(gene)
cat(sprintf("\n=== %s, the exposure with the most nominal hits, by choice ===\n", lead))
for (v in c("visit", "covars", "subsample", "scale")) {
    print(as.data.frame(specs %>% filter(gene == lead) %>%
        group_by(choice = v, level = .data[[v]]) %>%
        summarise(n = n(), median_est = round(median(estimate), 2),
                  nominal = sum(pval < 0.05), .groups = "drop")), row.names = FALSE)
}

# ── The curve ────────────────────────────────────────────────────────────────
curve_df <- specs %>% filter(!gene %in% special) %>%
    arrange(z) %>% mutate(rank = row_number(),
                          hit = if_else(pval < 0.05, "nominal p<0.05", "not significant"))

p <- ggplot(curve_df, aes(rank, z, colour = hit)) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed",
               colour = "grey60", linewidth = 0.3) +
    geom_point(size = 0.45) +
    scale_colour_manual(values = c("nominal p<0.05" = "#C0392B",
                                   "not significant" = "grey65"), name = NULL) +
    labs(x = "specification, ordered by effect size", y = "z (estimate / SE)",
         title = "Gene vs HbA1c across every defensible specification",
         subtitle = sprintf("%d specifications; %.1f%% reach nominal p<0.05; dashed lines at z = +/-1.96",
                            nrow(curve_df), 100 * mean(curve_df$pval < 0.05))) +
    theme_Publication()

ggsave(file.path(out_dir, "specification_curve.pdf"), p, width = 9, height = 5.5)

# Per-exposure spread, so a gene carried by one corner is visible as that.
p2 <- specs %>%
    mutate(gene = fct_reorder(gene, z, .fun = median)) %>%
    ggplot(aes(z, gene, colour = gene %in% special)) +
    geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_vline(xintercept = c(-1.96, 1.96), linetype = "dashed",
               colour = "grey60", linewidth = 0.3) +
    geom_jitter(height = 0.18, size = 0.5, alpha = 0.5) +
    scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#C0392B"),
                        labels = c("panel gene", "panel PC1"),
                        name = NULL) +
    labs(x = "z (estimate / SE)", y = NULL,
         title = "Every specification, per exposure",
         subtitle = "The panel axis is marked; every other row is a panel gene") +
    theme_Publication()

ggsave(file.path(out_dir, "specification_by_gene.pdf"), p2, width = 8, height = 8)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
