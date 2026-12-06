# HELIUS — specification curve for the osmoadaptation hypothesis
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Script 10 reports four tests, but those four sit at the end of a long chain of
# analytic choices, every one of which was made while looking at this data:
# which abundance source, which gene panel, how to score a genus, where to cut
# the groups, which covariates, which prevalence floor. Correcting four p-values
# says nothing about that chain.
#
# This script fits the SAME aggregate test under every defensible combination of
# those choices and reports the whole distribution, so the question becomes "how
# much does the answer depend on what we picked", not "what did the
# chosen path give".
#
# Varied here (all defensible, none a straw man):
#   abundance source   MetaPhlAn species aggregate | MetaPhlAn genus aggregate
#   gene panel         core | full (adds glutathione and general stress) |
#                      sodium-associated (the core families whose read abundance
#                      tracks energy-adjusted FFQ sodium in the same
#                      participants, in the direction the BacDive phenotype
#                      predicts: betL, mrpF, mrpG)
#   genus score        class breadth | raw family count
#   group cut          breadth >=2/<=1 | count >=3/<=1 | top vs bottom tercile
#   covariates         age+sex | age+sex+BMI
#   prevalence floor   5% | 10% | 20%
#   outcome            MAP | SBP | DBP
#
# A null that holds across the curve is a much stronger claim than a null on one
# path. A curve straddling zero with a few nominally significant corners is what
# a true null plus researcher degrees of freedom looks like.
#
# Section 1: Build the specification grid
# Section 2: Fit every specification
# Section 3: The curve, and what share of specifications would be "findings"

library(tidyverse)
library(ggthemes)
library(ggsci)

source(file.path("scripts", "1_helius", "3_osmorich", "gene_panel.R"))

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

assembly_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
out_dir <- cohort_out("results/1_helius/3_osmorich/osmo_specification_curve")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BUILD THE SPECIFICATION GRID
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.)))) %>%
    left_join(gene_class_map %>% select(gene, class), by = "gene")

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep, , drop = FALSE]
df <- clin %>% filter(sampleID %in% keep)
pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2

sp_map <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus), by = "mp_species") %>%
    mutate(gen_norm = norm_genus(mp_genus),
           prevalence = colMeans(ab > 0, na.rm = TRUE)[mp_species])

# The sodium panel is read from the profiling layer's diet output, so it is
# resolved once here and the failure is loud if that script has not been run.
sodium_panel <- sodium_associated_genes(unique(carriers$gene))
report_sodium_panel(unique(carriers$gene))

score_genera <- function(panel_choice, score_choice) {
    genes <- switch(panel_choice,
                    core     = core_genes(unique(carriers$gene)),
                    full     = full_genes(unique(carriers$gene)),
                    sodium   = sodium_panel,
                    stop("unknown panel: ", panel_choice))
    carriers %>%
        filter(classifiable, gene %in% genes) %>%
        group_by(taxon) %>%
        summarise(score = if (score_choice == "class breadth")
            n_distinct(class[carrier]) else sum(carrier), .groups = "drop") %>%
        mutate(gen_norm = norm_genus(taxon)) %>%
        group_by(gen_norm) %>%
        summarise(score = max(score), .groups = "drop")
}

assign_groups <- function(sc, cut_choice) {
    if (cut_choice == "breadth >=2 / <=1") {
        sc %>% mutate(group = case_when(score >= 2 ~ "resistant", score <= 1 ~ "sensitive",
                                        TRUE ~ "middle"))
    } else if (cut_choice == "count >=3 / <=1") {
        sc %>% mutate(group = case_when(score >= 3 ~ "resistant", score <= 1 ~ "sensitive",
                                        TRUE ~ "middle"))
    } else if (cut_choice == "any / none") {
        # The only cut a three-family panel can support, and defensible on the
        # wider panels too: carrying any of the panel against carrying none.
        sc %>% mutate(group = if_else(score >= 1, "resistant", "sensitive"))
    } else {
        hi <- quantile(sc$score, 2/3); lo <- quantile(sc$score, 1/3)
        sc %>% mutate(group = case_when(score >= hi ~ "resistant", score <= lo ~ "sensitive",
                                        TRUE ~ "middle"))
    }
}

grid <- expand_grid(
    abundance  = c("MetaPhlAn species", "MetaPhlAn genus"),
    panel      = c("core", "full", "sodium"),
    score      = c("class breadth", "raw count"),
    cut        = c("breadth >=2 / <=1", "count >=3 / <=1", "tercile", "any / none"),
    covars     = c("age+sex", "age+sex+BMI"),
    prev_floor = c(0.05, 0.10, 0.20),
    outcome    = c("MAP", "SBP", "DBP")
)
cat(sprintf("Specifications to fit: %d\n", nrow(grid)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: FIT EVERY SPECIFICATION
# ══════════════════════════════════════════════════════════════════════════════

cov_map <- list("age+sex"     = c("Age", "Sex"),
                "age+sex+BMI" = c("Age", "Sex", "BMI"))

fit_spec <- function(abundance, panel, score, cut, covars, prev_floor, outcome) {
    sc <- assign_groups(score_genera(panel, score), cut)
    res_gen <- sc$gen_norm[sc$group == "resistant"]
    # A cut that puts every genus on one side is not a specification of the
    # hypothesis, it is the whole community relabelled. The narrow panels make
    # this reachable: three families give a score of 0 or 1, and a tercile cut
    # on that calls all 240 genera resistant.
    if (length(res_gen) < 3 || length(res_gen) > nrow(sc) - 3) return(NULL)

    if (abundance == "MetaPhlAn species") {
        cols <- sp_map$mp_species[sp_map$gen_norm %in% res_gen &
                                      sp_map$prevalence >= prev_floor]
    } else {
        gsum <- sp_map %>% filter(gen_norm %in% res_gen) %>% pull(mp_species)
        gprev <- if (length(gsum)) mean(rowSums(ab[, gsum, drop = FALSE]) > 0) else 0
        cols <- if (gprev >= prev_floor) gsum else character()
    }
    if (length(cols) == 0) return(NULL)

    x <- log10(rowSums(ab[, cols, drop = FALSE], na.rm = TRUE) + pseudo)
    d <- df %>% mutate(load = x[sampleID])
    cv <- cov_map[[covars]]
    fm <- as.formula(paste(outcome, "~ load +", paste(cv, collapse = " + ")))
    m <- try(lm(fm, data = d), silent = TRUE)
    if (inherits(m, "try-error")) return(NULL)
    cf <- coef(summary(m))["load", ]
    tibble(n = nobs(m), n_taxa = length(cols), estimate = cf[1], se = cf[2], pval = cf[4])
}

specs <- grid %>%
    mutate(res = pmap(grid, fit_spec)) %>%
    filter(!map_lgl(res, is.null)) %>%
    unnest(res) %>%
    mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)

write.csv2(specs, file.path(out_dir, "specification_curve.csv"), row.names = FALSE)
cat(sprintf("Fitted: %d specifications\n", nrow(specs)))

# Which cells dropped out, so a panel that contributes few specifications is
# visible as that and not read as a panel that agreed with the others.
cat("\nSpecifications fitted and dropped, by panel and cut:\n")
print(as.data.frame(grid %>%
    left_join(specs %>% transmute(abundance, panel, score, cut, covars,
                                  prev_floor, outcome, ok = TRUE),
              by = c("abundance", "panel", "score", "cut", "covars",
                     "prev_floor", "outcome")) %>%
    group_by(panel, cut) %>%
    summarise(fitted = sum(!is.na(ok)), dropped = sum(is.na(ok)),
              .groups = "drop")), row.names = FALSE)
cat(paste("The panel and cut margins below are not independent: the three-family",
          "sodium panel can only be cut any/none, and that cut is degenerate on",
          "the wider panels, so the sodium row and the any/none row are largely",
          "the same specifications.\n"))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: THE CURVE
# ══════════════════════════════════════════════════════════════════════════════

summ <- specs %>%
    summarise(n_spec = n(),
              median_estimate = median(estimate),
              pct_negative = 100 * mean(estimate < 0),
              pct_nominal = 100 * mean(pval < 0.05),
              pct_nominal_negative = 100 * mean(pval < 0.05 & estimate < 0),
              pct_nominal_positive = 100 * mean(pval < 0.05 & estimate > 0),
              min_p = min(pval))
write.csv2(summ, file.path(out_dir, "curve_summary.csv"), row.names = FALSE)
cat("\n=== across all specifications ===\n"); print(as.data.frame(summ))

cat("\nBy outcome:\n")
print(as.data.frame(specs %>% group_by(outcome) %>%
    summarise(n = n(), median_est = round(median(estimate), 2),
              pct_nominal = round(100 * mean(pval < 0.05), 1), min_p = signif(min(pval), 3),
              .groups = "drop")))

cat("\nWhich choices move the estimate most (median by level):\n")
for (v in c("abundance", "panel", "score", "cut", "covars", "prev_floor")) {
    cat(sprintf("  %s:\n", v))
    print(as.data.frame(specs %>% group_by(level = .data[[v]]) %>%
        summarise(n = n(), median_est = round(median(estimate), 2),
                  pct_nominal = round(100 * mean(pval < 0.05), 1), .groups = "drop")))
}

ord <- specs %>% arrange(estimate) %>% mutate(rank = row_number())
p_curve <- ggplot(ord, aes(x = rank, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80", alpha = 0.5) +
    geom_point(aes(colour = pval < 0.05), size = 0.7) +
    scale_colour_manual(values = c("FALSE" = "grey35", "TRUE" = "#E64B35"),
                        labels = c("FALSE" = "p >= 0.05", "TRUE" = "p < 0.05"), name = NULL) +
    labs(x = "Specification, ordered by estimate", y = "mmHg per log10 abundance",
         title = "Specification curve: the osmoadaptation hypothesis under every analytic path",
         subtitle = sprintf(paste0("%d specifications varying abundance source, gene panel, ",
                                   "scoring, cut, covariates, prevalence floor and outcome.\n",
                                   "Median %+.2f mmHg; %.0f%% reach p < 0.05."),
                            nrow(specs), median(specs$estimate),
                            100 * mean(specs$pval < 0.05))) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))

panel_dat <- ord %>%
    mutate(prev_floor = paste0(100 * prev_floor, "%")) %>%
    pivot_longer(c(abundance, panel, score, cut, covars, prev_floor, outcome),
                 names_to = "choice", values_to = "level")
p_panel <- ggplot(panel_dat, aes(x = rank, y = level)) +
    geom_point(size = 0.25, colour = "grey25") +
    facet_grid(choice ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = NULL, y = NULL) +
    theme_Publication() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = rel(0.5)),
          strip.text.y.left = element_text(angle = 0, size = rel(0.5)),
          strip.placement = "outside", panel.grid.major.y = element_blank())

ggsave(file.path(out_dir, "specification_curve.pdf"),
       cowplot::plot_grid(p_curve, p_panel, ncol = 1, align = "v",
                          rel_heights = c(1, 1.1)),
       width = 12, height = 10)

cat("\nDone.\n")
