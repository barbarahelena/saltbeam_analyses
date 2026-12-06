# HELIUS — osmo-rich genera vs blood pressure at baseline
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Takes the focal genus set from 1_osmorich_genera_define.R, builds per-sample
# genus abundance from shotgun_abundance.RDS by summing the species in each
# genus (GTDB-to-MetaPhlAn matching at genus rank), and regresses baseline BP on
# log10 abundance.
#
# Exposures: each focal genus separately, plus an aggregate osmo-rich load
#            (summed abundance of the focal set).
# Outcomes:  SBP, DBP, MAP (lm) and HT_BPMed (logistic).
# Model:     y ~ log_abundance + Age + Sex; FDR per outcome
#            across the genera tested.
# Prevalence filter: genus present in >=10% of baseline samples.
#
# Negative control: the same models on the abundance-matched osmo-poor set, so a
# BP association can be read as specific to osmo-richness or not.
# Enterobacteriaceae control: the aggregate model refitted with Enterobacteriaceae
# abundance as a covariate, and with the focal set stripped of it.
#
# Section 1: Baseline cohort and genus abundance
# Section 2: Per-genus models
# Section 3: Aggregate osmo-rich load, with the two controls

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

set_dir <- "results/1_helius/3_osmorich/osmorich_genera"
# Cohort switch (SALTBEAM_HELIUS_COHORT); sourced here because out_dir is set
# before this script's other shared files are loaded.
source("scripts/helius_cohort.R")

out_dir <- cohort_out("results/1_helius/3_osmorich/osmorich_genera_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr   <- 0.10
covars       <- c("Age", "Sex")
outcomes_lm  <- c("SBP", "DBP", "MAP")
outcomes_bin <- c("HT_BPMed")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BASELINE COHORT AND GENUS ABUNDANCE
# ══════════════════════════════════════════════════════════════════════════════

clin <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")   # samples x species
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")    # species -> lineage

focal <- read.csv2(file.path(set_dir, "osmorich_genus_set.csv"), stringsAsFactors = FALSE)
poor  <- read.csv2(file.path(set_dir, "osmopoor_genus_set.csv"), stringsAsFactors = FALSE)
cat(sprintf("Focal genera: %d | osmo-poor control genera: %d\n", nrow(focal), nrow(poor)))

species_map <- tibble(species = colnames(abund)) %>%
    left_join(taxtab %>% transmute(species = Species,
                                   gen_norm = norm_genus(Genus),
                                   mp_family = Family),
              by = "species")

# per-sample abundance of a normalised genus name = sum over its species
genus_abundance <- function(gen_norms) {
    cols <- which(species_map$gen_norm %in% gen_norms)
    if (length(cols) == 0) return(NULL)
    tibble(sampleID = rownames(abund),
           ab        = rowSums(abund[, cols, drop = FALSE], na.rm = TRUE),
           n_species = length(cols))
}

# GTDB splits (Phascolarctobacterium / Phascolarctobacterium_A) normalise to one
# MetaPhlAn genus, so they would enter as duplicate exposures and be counted
# twice by FDR. Collapse on gen_norm, keeping the highest-scoring member; a name
# that lands in both sets is kept as osmo-rich.
all_sets <- bind_rows(
    focal %>% transmute(genus, gen_norm, family, osmo_rich, set = "osmo-rich"),
    poor  %>% transmute(genus, gen_norm, family, osmo_rich, set = "osmo-poor")
) %>%
    arrange(gen_norm, set, desc(osmo_rich))

# `genus` is the model key, so it has to stay a syntactically valid name; the
# merged GTDB names are kept in `label` for the tables and figures.
collapsed <- all_sets %>%
    group_by(gen_norm) %>%
    summarise(label = paste(genus, collapse = "/"), family = first(family),
              osmo_rich = max(osmo_rich), set = first(set), n_merged = n(),
              .groups = "drop") %>%
    mutate(genus = make.names(gen_norm))
cat(sprintf("Collapsed %d GTDB genus names to %d MetaPhlAn genera (%d merged)\n",
            nrow(all_sets), nrow(collapsed), sum(collapsed$n_merged > 1)))

ab_long <- collapsed %>%
    distinct(genus, label, gen_norm, set, family, osmo_rich) %>%
    pmap_dfr(function(genus, label, gen_norm, set, family, osmo_rich) {
        ga <- genus_abundance(gen_norm)
        if (is.null(ga)) return(NULL)
        ga %>% mutate(genus = genus, label = label, set = set,
                      family = family, osmo_rich = osmo_rich)
    })

df_base <- clin %>% filter(sampleID %in% rownames(abund))
cat(sprintf("Baseline participants with abundance data: %d\n", nrow(df_base)))

ab_long <- ab_long %>% filter(sampleID %in% df_base$sampleID)

prev <- ab_long %>%
    group_by(genus, label, set, family, osmo_rich, n_species) %>%
    summarise(prevalence = mean(ab > 0), mean_ab = mean(ab), .groups = "drop") %>%
    arrange(desc(prevalence))
write.csv2(prev, file.path(out_dir, "genus_prevalence.csv"), row.names = FALSE)

genera_keep <- prev %>% filter(prevalence >= detect_thr) %>% pull(genus)
cat(sprintf("Genera passing prevalence >=%.0f%%: %d (osmo-rich %d, osmo-poor %d)\n",
            detect_thr * 100, length(genera_keep),
            sum(prev$set[prev$genus %in% genera_keep] == "osmo-rich"),
            sum(prev$set[prev$genus %in% genera_keep] == "osmo-poor")))

# one pseudocount across the whole abundance distribution, as in 8a
ab_pseudo <- min(ab_long$ab[ab_long$ab > 0], na.rm = TRUE) / 2
ab_wide <- ab_long %>%
    filter(genus %in% genera_keep) %>%
    mutate(log_ab = log10(ab + ab_pseudo)) %>%
    select(sampleID, genus, log_ab) %>%
    pivot_wider(names_from = genus, values_from = log_ab)

df <- df_base %>% inner_join(ab_wide, by = "sampleID")
cat(sprintf("Model cohort: %d participants\n", nrow(df)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-GENUS MODELS
# ══════════════════════════════════════════════════════════════════════════════

fit_one <- function(dat, exposure, outcome, binary, extra = character()) {
    rhs <- paste(c(exposure, covars, extra), collapse = " + ")
    fm  <- as.formula(paste(outcome, "~", rhs))
    mod <- if (binary) {
        glm(fm, data = dat, family = binomial)
    } else {
        lm(fm, data = dat)
    }
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(outcome  = outcome,
           exposure = exposure,
           n        = nobs(mod),
           estimate = cf[exposure, 1],
           se       = cf[exposure, 2],
           pval     = cf[exposure, 4])
}

genera_modelled <- intersect(genera_keep, names(df))

res_genus <- bind_rows(
    map_dfr(outcomes_lm, function(o)
        map_dfr(genera_modelled, ~ fit_one(df, .x, o, binary = FALSE))),
    map_dfr(outcomes_bin, function(o)
        map_dfr(genera_modelled, ~ fit_one(df, .x, o, binary = TRUE)))
) %>%
    left_join(prev %>% transmute(exposure = genus, label, set, family, osmo_rich,
                                 prevalence, mean_ab),
              by = "exposure") %>%
    group_by(outcome) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    arrange(outcome, pval)

write.csv2(res_genus, file.path(out_dir, "osmorich_genus_bp_models.csv"), row.names = FALSE)

cat("\nNominally significant genus-BP associations:\n")
print(as.data.frame(res_genus %>% filter(pval < 0.05) %>%
                        select(outcome, label, set, family, osmo_rich, n,
                               estimate, se, pval, qval)))

cat("\nFDR-significant (q < 0.05):\n")
print(as.data.frame(res_genus %>% filter(qval < 0.05) %>%
                        select(outcome, label, set, osmo_rich, estimate, pval, qval)))

# hit rate in each set: if osmo-richness matters, the osmo-rich set should carry
# more nominal hits than the osmo-poor set of comparable size
hit_rate <- res_genus %>%
    group_by(outcome, set) %>%
    summarise(n_tested = n(), n_nominal = sum(pval < 0.05),
              pct_nominal = 100 * mean(pval < 0.05), .groups = "drop")
write.csv2(hit_rate, file.path(out_dir, "hit_rate_by_set.csv"), row.names = FALSE)
cat("\nNominal hit rate by set:\n"); print(as.data.frame(hit_rate))

p_vol <- res_genus %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = estimate, y = -log10(pval), colour = set)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(aes(size = osmo_rich), alpha = 0.75) +
    ggrepel::geom_text_repel(data = ~ filter(.x, pval < 0.05),
                             aes(label = label), size = 2.6, max.overlaps = 20,
                             show.legend = FALSE) +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_manual(values = c("osmo-rich" = "#E64B35", "osmo-poor" = "#4DBBD5")) +
    labs(x = "Estimate per log10 abundance (mmHg)", y = expression(-log[10](p)),
         colour = NULL, size = "Osmo-richness",
         title = "Genus abundance vs baseline blood pressure",
         subtitle = sprintf("adjusted for %s; n = %d", paste(covars, collapse = ", "), nrow(df))) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_genus_bp_volcano.pdf"), p_vol, width = 11, height = 5)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: AGGREGATE OSMO-RICH LOAD, WITH CONTROLS
# ══════════════════════════════════════════════════════════════════════════════

# built from the collapsed sets, so the two loads cannot share a genus
rich_norm     <- collapsed$gen_norm[collapsed$set == "osmo-rich"]
poor_norm     <- collapsed$gen_norm[collapsed$set == "osmo-poor"]
entero_genera <- collapsed$gen_norm[collapsed$set == "osmo-rich" &
                                        collapsed$family == "Enterobacteriaceae"]

aggregate_load <- function(gen_norms, label) {
    ga <- genus_abundance(gen_norms)
    if (is.null(ga)) return(NULL)
    ga %>% transmute(sampleID, !!label := log10(ab + ab_pseudo))
}

agg <- reduce(list(
    aggregate_load(rich_norm, "osmorich_load"),
    aggregate_load(setdiff(rich_norm, entero_genera), "osmorich_load_noentero"),
    aggregate_load(entero_genera, "entero_load"),
    aggregate_load(poor_norm, "osmopoor_load")
), ~ inner_join(.x, .y, by = "sampleID"))

# Enterobacteriaceae at the MetaPhlAn family rank, not just the focal genera, so
# the covariate is the whole family, not the part that scored osmo-rich.
entero_cols <- which(species_map$mp_family == "Enterobacteriaceae")
agg <- agg %>%
    left_join(tibble(sampleID = rownames(abund),
                     entero_family = log10(rowSums(abund[, entero_cols, drop = FALSE],
                                                   na.rm = TRUE) + ab_pseudo)),
              by = "sampleID")

df_agg <- df_base %>% inner_join(agg, by = "sampleID")
cat(sprintf("\nAggregate-model cohort: %d participants\n", nrow(df_agg)))

agg_specs <- list(
    list(exposure = "osmorich_load",          extra = character(),      spec = "osmo-rich load"),
    list(exposure = "osmorich_load",          extra = "entero_family",  spec = "osmo-rich load + Enterobacteriaceae"),
    list(exposure = "osmorich_load_noentero", extra = character(),      spec = "osmo-rich load, Enterobacteriaceae removed"),
    list(exposure = "entero_load",            extra = character(),      spec = "Enterobacteriaceae focal genera only"),
    list(exposure = "osmopoor_load",          extra = character(),      spec = "osmo-poor load (negative control)")
)

res_agg <- bind_rows(
    map_dfr(outcomes_lm, function(o)
        map_dfr(agg_specs, function(s) {
            r <- fit_one(df_agg, s$exposure, o, binary = FALSE, extra = s$extra)
            if (is.null(r)) return(NULL)
            r %>% mutate(spec = s$spec)
        })),
    map_dfr(outcomes_bin, function(o)
        map_dfr(agg_specs, function(s) {
            r <- fit_one(df_agg, s$exposure, o, binary = TRUE, extra = s$extra)
            if (is.null(r)) return(NULL)
            r %>% mutate(spec = s$spec)
        }))
) %>%
    group_by(outcome) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    select(outcome, spec, exposure, n, estimate, se, pval, qval) %>%
    arrange(outcome, pval)

write.csv2(res_agg, file.path(out_dir, "osmorich_load_bp_models.csv"), row.names = FALSE)
cat("\nAggregate osmo-rich load vs BP:\n"); print(as.data.frame(res_agg))

p_agg <- res_agg %>%
    filter(outcome %in% outcomes_lm) %>%
    mutate(spec = fct_rev(factor(spec, levels = map_chr(agg_specs, "spec")))) %>%
    ggplot(aes(x = estimate, y = spec, colour = pval < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se)) +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_manual(values = c("FALSE" = "grey55", "TRUE" = "#E64B35"),
                        labels = c("FALSE" = "p >= 0.05", "TRUE" = "p < 0.05")) +
    labs(x = "mmHg per log10 abundance", y = NULL, colour = NULL,
         title = "Aggregate osmo-rich load vs baseline blood pressure",
         subtitle = sprintf("adjusted for %s; n = %d", paste(covars, collapse = ", "), nrow(df_agg))) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_load_bp_forest.pdf"), p_agg, width = 11, height = 5)

cat("\nDone.\n")
