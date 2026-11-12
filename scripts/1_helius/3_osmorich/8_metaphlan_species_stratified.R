# HELIUS — osmo-scored species vs blood pressure, stratified
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Script 7's design, run separately within each level of a stratifying
# variable. Two stratifications are produced, each into its own subfolder:
#   by_ethnicity  Dutch vs South-Asian Surinamese — the only two of the six
#                 HELIUS groups with samples here. Stratifying rather than
#                 adjusting means ethnicity cannot absorb salt-intake variation.
#   by_sex        Male vs Female.
#
# The stratifier is dropped from the covariates, since it is constant within a
# stratum. The prevalence floor is applied WITHIN each stratum, because species
# prevalence differs between groups; the concordance plot uses the species that
# clear it in both.
#
# The concordance panel is the point of stratifying here: two samples from one
# cohort, same protocol, so a species' estimate should agree between them. How
# far it does is a direct read on how much of the per-species signal is noise.
#
# Section 1: Scores, strata and per-species models
# Section 2: Forest plots per group and stratum
# Section 3: Continuous score, pooled effects, and between-stratum concordance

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
base_out     <- "results/1_helius/metaphlan_osmo_stratified"

detect_thr    <- 0.10
cut_resistant <- osmo_cuts()$resistant   # from gene_panel.R
cut_sensitive <- osmo_cuts()$sensitive
base_covars   <- c("Age", "Sex", "EthnicityTot")
min_stratum_n <- 50

# each entry: the stratifying column and the subfolder its outputs go to
stratifications <- list(
    list(var = "EthnicityTot", dir = "by_ethnicity", label = "ethnicity"),
    list(var = "Sex",          dir = "by_sex",       label = "sex")
)
outcomes_lm   <- c("SBP", "DBP", "MAP")
outcomes_bin  <- c("HT_BPMed")
grp_cols      <- c(osmoresistant = "#E64B35", osmosensitive = "#4DBBD5")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))
safe <- function(x) str_replace_all(x, "[^A-Za-z0-9]+", "_")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SCORES, STRATA AND PER-SPECIES MODELS
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))
panel        <- report_panel(unique(carriers$gene))
n_core_panel <- length(panel$core)

genus_norm <- score_genera_by_class(
        file.path(assembly_dir, "saltgene_carriers_genus.csv")) %>%
    mutate(gen_norm = norm_genus(taxon)) %>%
    group_by(gen_norm) %>%
    summarise(osmo_score = max(osmo_score), .groups = "drop")
cat(sprintf("Scoring by distinct mechanism classes; resistant >=%d, sensitive <=%d\n",
            osmo_cuts()$resistant, osmo_cuts()$sensitive))

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep_samples <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep_samples, , drop = FALSE]
df_base <- clin %>% filter(sampleID %in% keep_samples)

species_meta <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus), by = "mp_species") %>%
    mutate(gen_norm = norm_genus(mp_genus)) %>%
    inner_join(genus_norm, by = "gen_norm") %>%
    mutate(group = case_when(osmo_score >= cut_resistant ~ "osmoresistant",
                             osmo_score <= cut_sensitive ~ "osmosensitive",
                             TRUE ~ "intermediate"))

pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2   # one pseudocount for all strata


# ── Run the whole pipeline within the levels of one stratifying variable ──────
run_stratification <- function(strat_var, sub_dir, label) {

cat(sprintf("\n\n################ STRATIFIED BY %s ################\n", toupper(label)))
out_dir <- file.path(base_out, sub_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars <- setdiff(base_covars, strat_var)   # the stratifier is constant within a stratum
df_all <- df_base %>% mutate(stratum = as.character(.data[[strat_var]])) %>%
    filter(!is.na(stratum))
strata <- df_all %>% count(stratum) %>% filter(n >= min_stratum_n) %>% pull(stratum)
cat(sprintf("Covariates within stratum: %s\n", paste(covars, collapse = ", ")))
print(as.data.frame(df_all %>% count(stratum)))

run_stratum <- function(st) {
    d <- df_all %>% filter(stratum == st)
    ab_s <- ab[d$sampleID, , drop = FALSE]
    prev <- colMeans(ab_s > 0, na.rm = TRUE)

    tested <- species_meta %>%
        mutate(prevalence = prev[mp_species], mean_rel = colMeans(ab_s, na.rm = TRUE)[mp_species]) %>%
        filter(prevalence >= detect_thr) %>%
        mutate(key = make.names(mp_species))

    cat(sprintf("\n%s: n = %d | species tested = %d (resistant %d, sensitive %d, intermediate %d)\n",
                st, nrow(d), nrow(tested),
                sum(tested$group == "osmoresistant"), sum(tested$group == "osmosensitive"),
                sum(tested$group == "intermediate")))

    la <- log10(ab_s[, tested$mp_species, drop = FALSE] + pseudo)
    colnames(la) <- tested$key
    dd <- d %>% left_join(as_tibble(la, rownames = "sampleID"), by = "sampleID")

    fit <- function(exposure, outcome, binary) {
        fm <- as.formula(paste(outcome, "~", paste(c(exposure, covars), collapse = " + ")))
        mod <- try(if (binary) glm(fm, data = dd, family = binomial) else lm(fm, data = dd),
                   silent = TRUE)
        if (inherits(mod, "try-error")) return(NULL)
        cf <- summary(mod)$coefficients
        if (!exposure %in% rownames(cf)) return(NULL)
        tibble(key = exposure, outcome = outcome, n = nobs(mod),
               estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
    }

    bind_rows(
        map_dfr(outcomes_lm,  function(o) map_dfr(tested$key, ~ fit(.x, o, FALSE))),
        map_dfr(outcomes_bin, function(o) map_dfr(tested$key, ~ fit(.x, o, TRUE)))
    ) %>%
        left_join(tested %>% select(key, mp_species, mp_genus, osmo_score, group,
                                    prevalence, mean_rel), by = "key") %>%
        group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup() %>%
        mutate(stratum = st)
}

res <- map_dfr(strata, run_stratum)
write.csv2(res, file.path(out_dir, "species_bp_models_stratified.csv"), row.names = FALSE)

cat("\nFDR-significant species within a stratum (q < 0.05):\n")
print(as.data.frame(res %>% filter(qval < 0.05) %>%
                        select(stratum, outcome, mp_species, osmo_score, group,
                               n, estimate, se, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: FOREST PLOTS PER GROUP AND STRATUM
# ══════════════════════════════════════════════════════════════════════════════

forest_for <- function(grp, st) {
    d <- res %>% filter(group == grp, stratum == st, outcome %in% outcomes_lm,
                        is.finite(se), se > 0)
    if (nrow(d) == 0) return(NULL)
    ord <- d %>% filter(outcome == "SBP") %>% arrange(estimate) %>% pull(mp_species)
    d <- d %>% filter(mp_species %in% ord) %>%
        mutate(mp_species = factor(mp_species, levels = ord),
               lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
               sig = case_when(qval < 0.05 ~ "q < 0.05", pval < 0.05 ~ "p < 0.05",
                               TRUE ~ "ns"))
    pooled <- d %>% group_by(outcome) %>%
        summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2),
                  se_pooled = sqrt(1 / sum(1 / se^2)),
                  n_nominal = sum(pval < 0.05), .groups = "drop") %>%
        mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)),
               lab = sprintf("pooled %+.3f (p = %.2f)\n%d/%d at p < 0.05 (chance %.1f)",
                             pooled, pval, n_nominal, k, 0.05 * k))
    n_sp <- n_distinct(d$mp_species)
    p <- ggplot(d, aes(x = estimate, y = mp_species)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_vline(data = pooled, aes(xintercept = pooled),
                   colour = unname(grp_cols[grp]), linewidth = 0.5) +
        geom_errorbarh(aes(xmin = lo, xmax = hi, colour = sig), height = 0, linewidth = 0.35) +
        geom_point(aes(colour = sig, size = 1 / se)) +
        geom_label(data = pooled, inherit.aes = FALSE, aes(x = Inf, y = -Inf, label = lab),
                   hjust = 1, vjust = -0.2, size = 2.2, fill = "white",
                   colour = unname(grp_cols[grp])) +
        facet_wrap(~ outcome, scales = "free_x") +
        scale_colour_manual(values = c("ns" = "grey60", "p < 0.05" = "#E64B35",
                                       "q < 0.05" = "#3C5488"), name = NULL) +
        scale_size_continuous(range = c(0.4, 2.2), guide = "none") +
        labs(x = "mmHg per log10 relative abundance", y = NULL,
             title = sprintf("%s species — %s", grp, st),
             subtitle = sprintf(paste0("%d species, n = %d participants, adjusted for age ",
                                       "and sex only (ethnicity constant within stratum).\n",
                                       "Ordered by SBP estimate; coloured line = pooled effect."),
                                n_sp, max(d$n))) +
        theme_Publication() +
        theme(axis.text.y = element_text(size = if (n_sp > 60) rel(0.33) else rel(0.65)),
              panel.grid.major.y = element_blank(),
              plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
    ggsave(file.path(out_dir, sprintf("forest_%s_%s.pdf", grp, safe(st))), p,
           width = 13, height = max(5, min(17, 1.8 + 0.12 * n_sp)))
    pooled %>% mutate(group = grp, stratum = st)
}

pooled_all <- map_dfr(strata, function(st)
    map_dfr(c("osmoresistant", "osmosensitive"), ~ forest_for(.x, st)))
write.csv2(pooled_all, file.path(out_dir, "pooled_by_group_stratum.csv"), row.names = FALSE)
cat("\nPooled effect by group and stratum:\n")
print(as.data.frame(pooled_all %>%
                        select(stratum, group, outcome, k, pooled, se_pooled, pval, n_nominal) %>%
                        arrange(group, outcome, stratum)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: CONTINUOUS SCORE, POOLED COMPARISON, CONCORDANCE
# ══════════════════════════════════════════════════════════════════════════════

cont <- map_dfr(strata, function(st)
    map_dfr(c(outcomes_lm, outcomes_bin), function(o) {
        d <- res %>% filter(stratum == st, outcome == o, is.finite(se), se > 0)
        m <- lm(estimate ~ osmo_score, data = d, weights = 1 / se^2)
        cf <- coef(summary(m))["osmo_score", ]
        tibble(stratum = st, outcome = o, n_species = nrow(d),
               slope = cf[1], se = cf[2], pval = cf[4])
    }))
write.csv2(cont, file.path(out_dir, "continuous_score_stratified.csv"), row.names = FALSE)
cat("\nContinuous score slope by stratum:\n"); print(as.data.frame(cont))

fit_lines <- cont %>% filter(outcome %in% outcomes_lm)
p_cont <- res %>%
    filter(outcome %in% outcomes_lm, is.finite(se), se > 0) %>%
    ggplot(aes(x = osmo_score, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_point(aes(size = 1 / se, colour = prevalence), alpha = 0.8) +
    geom_smooth(aes(weight = 1 / se^2), method = "lm", se = TRUE,
                colour = "#E64B35", fill = "#E64B35", alpha = 0.12, linewidth = 0.6) +
    geom_text(data = fit_lines, inherit.aes = FALSE,
              aes(x = Inf, y = Inf, label = sprintf("slope %+.3f  p = %.2f", slope, pval)),
              hjust = 1.05, vjust = 1.6, size = 2.5, colour = "#E64B35") +
    facet_grid(stratum ~ outcome, scales = "free_y") +
    scale_colour_viridis_c(option = "mako", direction = -1, end = 0.85,
                           labels = scales::label_percent(accuracy = 1), name = "Prevalence",
                           guide = guide_colourbar(barwidth = 10, barheight = 0.5,
                                                   title.position = "top", title.hjust = 0.5)) +
    scale_size_continuous(range = c(0.6, 3.5), guide = "none") +
    labs(x = "Distinct osmoadaptation mechanisms carried by the genus (of 6)",
         y = "mmHg per log10 relative abundance",
         title = "Abundance-BP slope against genus osmoadaptation score, by ethnic stratum",
         subtitle = "Adjusted for age and sex; red line = inverse-variance weighted fit") +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "continuous_score_by_stratum.pdf"), p_cont, width = 12, height = 7.5)

p_pool <- pooled_all %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = pooled, y = stratum, colour = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = pooled - 1.96 * se_pooled, xmax = pooled + 1.96 * se_pooled),
                    position = position_dodge(width = 0.5), size = 0.5) +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_manual(values = grp_cols, name = NULL) +
    labs(x = "Pooled mmHg per log10 relative abundance", y = NULL,
         title = "Pooled abundance-BP effect by osmo group and ethnic stratum",
         subtitle = "The design predicts the two colours separate, consistently in both strata") +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "pooled_by_group_stratum.pdf"), p_pool, width = 11, height = 4.5)

# concordance: does a species behave the same way in both strata?
if (length(strata) == 2) {
    conc <- res %>%
        filter(outcome %in% outcomes_lm, is.finite(se), se > 0) %>%
        select(mp_species, group, osmo_score, outcome, stratum, estimate, se) %>%
        pivot_wider(names_from = stratum, values_from = c(estimate, se)) %>%
        drop_na()
    a <- paste0("estimate_", strata[1]); b <- paste0("estimate_", strata[2])
    conc_stats <- conc %>% group_by(outcome) %>%
        summarise(n_species = n(), r = cor(.data[[a]], .data[[b]]),
                  same_sign = mean(sign(.data[[a]]) == sign(.data[[b]])), .groups = "drop")
    write.csv2(conc_stats, file.path(out_dir, "concordance_stats.csv"), row.names = FALSE)
    cat("\nConcordance of per-species estimates between strata:\n")
    print(as.data.frame(conc_stats))

    p_conc <- ggplot(conc, aes(x = .data[[a]], y = .data[[b]])) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_abline(slope = 1, intercept = 0, colour = "grey40") +
        geom_point(aes(colour = group, size = osmo_score), alpha = 0.75) +
        geom_smooth(method = "lm", se = FALSE, colour = "#E64B35", linewidth = 0.5) +
        geom_text(data = conc_stats, inherit.aes = FALSE,
                  aes(x = -Inf, y = Inf, label = sprintf("r = %.2f, same sign %.0f%%",
                                                         r, 100 * same_sign)),
                  hjust = -0.08, vjust = 1.6, size = 2.7, colour = "#E64B35") +
        facet_wrap(~ outcome, scales = "free") +
        scale_colour_manual(values = c(grp_cols, intermediate = "grey65"), name = NULL) +
        scale_size_continuous(range = c(0.8, 3.5), name = "Osmo score") +
        labs(x = sprintf("Estimate in %s", strata[1]), y = sprintf("Estimate in %s", strata[2]),
             title = "Does a species behave the same way in both strata?",
             subtitle = "Grey line = identity. Scatter around it with r near zero means the two strata disagree") +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
    ggsave(file.path(out_dir, "concordance_between_strata.pdf"), p_conc, width = 12, height = 5)
}


invisible(list(res = res, pooled = pooled_all, cont = cont))
}

results <- map(stratifications, function(x)
    run_stratification(x$var, x$dir, x$label))

cat("\nDone.\n")
