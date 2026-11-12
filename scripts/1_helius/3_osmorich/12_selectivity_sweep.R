# HELIUS — does being more selective about osmoresistant taxa strengthen the signal?
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# If abundance of osmoadaptation-carrying taxa really tracks blood pressure, then
# restricting to the taxa that carry the machinery most convincingly should make
# the association stronger, not weaker. This script tests that directly: the
# aggregate exposure of script 10, refitted at every level of cut stringency.
#
# The aggregate design is used rather than per-species models because it stays
# estimable on small groups — one exposure, one test per cut, so a group of 12
# species is still a well-posed question.
#
# Scores swept (both unadjusted for genome size; see 9_osmo_score_residual.R for
# why the residual version is not used):
#   class breadth  >=1 ... >=4 distinct osmoadaptation mechanisms
#   raw count      >=1 ... >=8 core families
#
# What to look for: an effect that moves away from zero as the cut tightens is
# evidence for the hypothesis. An effect that stays at zero while the CI widens
# means selectivity buys nothing and the question is closed.
#
# Section 1: Scores and the exposure builder
# Section 2: The sweep
# Section 3: Effect against selectivity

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

assembly_dir <- "results/1_helius/saltgenes_assembly_helius"
out_dir      <- "results/1_helius/osmo_selectivity_sweep"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr <- 0.10
covars     <- c("Age", "Sex", "EthnicityTot")
outcomes   <- c("MAP", "SBP", "DBP")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SCORES AND THE EXPOSURE BUILDER
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.)))) %>%
    left_join(gene_class_map %>% select(gene, class), by = "gene")
cores <- core_genes(unique(carriers$gene))

scores <- carriers %>%
    filter(classifiable, gene %in% cores) %>%
    group_by(taxon) %>%
    summarise(breadth = n_distinct(class[carrier]), count = sum(carrier), .groups = "drop") %>%
    mutate(gen_norm = norm_genus(taxon)) %>%
    group_by(gen_norm) %>%
    summarise(breadth = max(breadth), count = max(count), .groups = "drop")

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep, , drop = FALSE]
df <- clin %>% filter(sampleID %in% keep)
pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2

sp_map <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus), by = "mp_species") %>%
    mutate(gen_norm = norm_genus(mp_genus),
           prevalence = colMeans(ab > 0, na.rm = TRUE)[mp_species]) %>%
    filter(prevalence >= detect_thr)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: THE SWEEP
# ══════════════════════════════════════════════════════════════════════════════

fit_cut <- function(score_name, cut, outcome) {
    sel <- scores$gen_norm[scores[[score_name]] >= cut]
    cols <- sp_map$mp_species[sp_map$gen_norm %in% sel]
    if (length(cols) < 2) return(NULL)
    x <- log10(rowSums(ab[, cols, drop = FALSE], na.rm = TRUE) + pseudo)
    d <- df %>% mutate(load = x[sampleID])
    fm <- as.formula(paste(outcome, "~ load +", paste(covars, collapse = " + ")))
    m <- lm(fm, data = d)
    cf <- coef(summary(m))["load", ]
    tibble(score = score_name, cut = cut, outcome = outcome,
           n_genera = length(sel), n_species = length(cols),
           mean_load = mean(10^x, na.rm = TRUE),
           estimate = cf[1], se = cf[2], pval = cf[4],
           lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
}

sweep <- bind_rows(
    expand_grid(score = "breadth", cut = 1:4, outcome = outcomes),
    expand_grid(score = "count",   cut = 1:8, outcome = outcomes)
) %>%
    pmap_dfr(function(score, cut, outcome) fit_cut(score, cut, outcome))

sweep <- sweep %>%
    group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
write.csv2(sweep, file.path(out_dir, "selectivity_sweep.csv"), row.names = FALSE)

cat("=== class breadth ===\n")
print(as.data.frame(sweep %>% filter(score == "breadth") %>%
    select(cut, outcome, n_genera, n_species, estimate, lo, hi, pval, qval) %>%
    arrange(outcome, cut)))
cat("\n=== raw family count ===\n")
print(as.data.frame(sweep %>% filter(score == "count") %>%
    select(cut, outcome, n_genera, n_species, estimate, lo, hi, pval, qval) %>%
    arrange(outcome, cut)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: EFFECT AGAINST SELECTIVITY
# ══════════════════════════════════════════════════════════════════════════════

# Is there a trend in the estimate as the cut tightens? Fitted per score and
# outcome, weighted by precision; the cuts are nested so this is descriptive,
# not a formal test.
trend <- sweep %>%
    group_by(score, outcome) %>%
    filter(n() >= 3) %>%
    summarise(k = n(),
              slope_per_cut = coef(lm(estimate ~ cut, weights = 1 / se^2))[2],
              widest_ci = max(hi - lo),
              narrowest_ci = min(hi - lo), .groups = "drop")
write.csv2(trend, file.path(out_dir, "selectivity_trend.csv"), row.names = FALSE)
cat("\n=== does the estimate move as the cut tightens? ===\n")
print(as.data.frame(trend))

p <- sweep %>%
    mutate(score = recode(score, breadth = "Distinct mechanisms (class breadth)",
                          count = "Core gene families (raw count)")) %>%
    ggplot(aes(x = cut, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#E64B35", alpha = 0.12) +
    geom_line(colour = "#E64B35", linewidth = 0.6) +
    geom_point(aes(size = n_species), colour = "#E64B35") +
    geom_text(aes(label = n_species, y = hi), vjust = -0.6, size = 2.2, colour = "grey35") +
    facet_grid(outcome ~ score, scales = "free_x") +
    scale_size_continuous(range = c(0.8, 3), guide = "none") +
    scale_x_continuous(breaks = 1:8) +
    labs(x = "Minimum score required to be called osmoresistant (more selective to the right)",
         y = "mmHg per log10 relative abundance",
         title = "Does being more selective strengthen the association?",
         subtitle = paste0("Aggregate abundance of the selected taxa, adjusted for age, sex ",
                           "and ethnicity. Numbers = species in the group.\n",
                           "The hypothesis predicts the line moves away from zero to the ",
                           "right; a flat line at zero with a widening band does not.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "selectivity_sweep.pdf"), p, width = 11, height = 8)

cat("\nDone.\n")
