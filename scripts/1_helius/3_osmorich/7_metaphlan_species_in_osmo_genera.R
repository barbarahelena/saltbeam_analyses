# HELIUS — MetaPhlAn species inside the scored genera, abundance vs BP
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Same two-step design as script 6 — the osmoadaptation score selects, abundance
# is the exposure — but each layer now uses the source that measures it best:
#
#   score      genus rank, from the carrier catalogue (core panel). Genus scores
#              pool many more bins than species scores, so they are the better
#              estimated of the two.
#   abundance  MetaPhlAn species, not bin depth. Depth tops out near 60%
#              prevalence because binning recovers ~26 genomes per sample, while
#              MetaPhlAn reaches 96% for common species, so far more species
#              clear the prevalence floor.
#
# Every MetaPhlAn species inherits its genus's score, which means within-genus
# differences are lost by construction. That is defensible here because genus
# membership explains 83.5% of the variance in species-level osmo scores, and it
# is the price of the much better species detection.
#
# No n_bins term: MetaPhlAn abundance does not depend on assembly or binning, so
# the technical covariate that scripts 4-6 needed does not apply.
#
# Section 1: Genus scores bridged to MetaPhlAn species
# Section 2: Per-species abundance vs BP
# Section 3: Continuous score, and the resistant/sensitive contrast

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
out_dir      <- "results/1_helius/metaphlan_osmo_genera_bp"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr    <- 0.10
cut_resistant <- osmo_cuts()$resistant   # from gene_panel.R
cut_sensitive <- osmo_cuts()$sensitive
covars        <- c("Age", "Sex", "EthnicityTot")
outcomes_lm   <- c("SBP", "DBP", "MAP")
outcomes_bin  <- c("HT_BPMed")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: GENUS SCORES BRIDGED TO METAPHLAN SPECIES
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))

panel        <- report_panel(unique(carriers$gene))
n_core_panel <- length(panel$core)

genus_scores <- score_genera_by_class(
        file.path(assembly_dir, "saltgene_carriers_genus.csv")) %>%
    rename(gtdb_genus = taxon) %>%
    mutate(gen_norm = norm_genus(gtdb_genus))
cat(sprintf("Scoring by distinct mechanism classes; resistant >=%d, sensitive <=%d\n",
            osmo_cuts()$resistant, osmo_cuts()$sensitive))

# a MetaPhlAn genus can receive several GTDB genera (Blautia / Blautia_A); take
# the highest score, consistent with script 2's collapse rule
genus_norm <- genus_scores %>%
    group_by(gen_norm) %>%
    summarise(osmo_score = max(osmo_score),
              gtdb_names = paste(sort(gtdb_genus), collapse = "/"),
              n_merged = n(), .groups = "drop")
cat(sprintf("Scored GTDB genera: %d -> %d normalised names (%d merged)\n",
            nrow(genus_scores), nrow(genus_norm), sum(genus_norm$n_merged > 1)))

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep_samples <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep_samples, , drop = FALSE]
df <- clin %>% filter(sampleID %in% keep_samples)
cat(sprintf("Baseline participants with MetaPhlAn abundance: %d\n", nrow(df)))

species_tab <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus),
              by = "mp_species") %>%
    mutate(gen_norm   = norm_genus(mp_genus),
           prevalence = colMeans(ab > 0, na.rm = TRUE)[mp_species],
           mean_rel   = colMeans(ab, na.rm = TRUE)[mp_species]) %>%
    inner_join(genus_norm, by = "gen_norm")

cat(sprintf("MetaPhlAn species: %d | in a scored genus: %d | also prevalence >=%.0f%%: %d\n",
            ncol(ab), nrow(species_tab), 100 * detect_thr,
            sum(species_tab$prevalence >= detect_thr)))

tested <- species_tab %>%
    filter(prevalence >= detect_thr) %>%
    mutate(key   = make.names(mp_species),
           group = case_when(osmo_score >= cut_resistant ~ "osmoresistant",
                             osmo_score <= cut_sensitive ~ "osmosensitive",
                             TRUE ~ "intermediate"))

cat(sprintf("\nSpecies tested: %d, from %d genera\n", nrow(tested), n_distinct(tested$gen_norm)))
cat("  genus osmo-score distribution across those species: ")
print(table(tested$osmo_score))
print(as.data.frame(tested %>% count(group, name = "n_species")))
write.csv2(tested %>% select(mp_species, mp_genus, gtdb_names, osmo_score, group,
                             prevalence, mean_rel) %>% arrange(desc(osmo_score)),
           file.path(out_dir, "species_scored.csv"), row.names = FALSE)

cat("\nHighest-scoring species tested:\n")
print(as.data.frame(tested %>% arrange(desc(osmo_score), desc(prevalence)) %>%
                        select(mp_species, osmo_score, prevalence, mean_rel) %>% head(12)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-SPECIES ABUNDANCE VS BP
# ══════════════════════════════════════════════════════════════════════════════

pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2
log_ab <- log10(ab[, tested$mp_species, drop = FALSE] + pseudo)
colnames(log_ab) <- tested$key
dd <- df %>% left_join(as_tibble(log_ab, rownames = "sampleID"), by = "sampleID")

fit_one <- function(exposure, outcome, binary) {
    fm <- as.formula(paste(outcome, "~", paste(c(exposure, covars), collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dd, family = binomial) else lm(fm, data = dd),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(key = exposure, outcome = outcome, n = nobs(mod),
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

res <- bind_rows(
    map_dfr(outcomes_lm,  function(o) map_dfr(tested$key, ~ fit_one(.x, o, FALSE))),
    map_dfr(outcomes_bin, function(o) map_dfr(tested$key, ~ fit_one(.x, o, TRUE)))
) %>%
    left_join(tested %>% select(key, mp_species, mp_genus, osmo_score, group,
                                prevalence, mean_rel), by = "key") %>%
    group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup() %>%
    arrange(outcome, pval)

write.csv2(res, file.path(out_dir, "species_abundance_bp_models.csv"), row.names = FALSE)

cat("\nFDR-significant species (q < 0.05):\n")
print(as.data.frame(res %>% filter(qval < 0.05) %>%
                        select(outcome, mp_species, osmo_score, group, n,
                               estimate, se, pval, qval)))

cat("\nTop 4 per outcome:\n")
print(as.data.frame(res %>% group_by(outcome) %>% slice_min(pval, n = 4) %>% ungroup() %>%
                        select(outcome, mp_species, osmo_score, group, estimate, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: CONTINUOUS SCORE AND THE GROUP CONTRAST
# ══════════════════════════════════════════════════════════════════════════════

cont_fit <- function(o, drop_top = FALSE) {
    d <- res %>% filter(outcome == o, is.finite(se), se > 0)
    if (drop_top) d <- d %>% filter(osmo_score < max(osmo_score))
    m <- lm(estimate ~ osmo_score, data = d, weights = 1 / se^2)
    cf <- coef(summary(m))["osmo_score", ]
    tibble(outcome = o, spec = if (drop_top) "excl. top-scoring genus" else "all species",
           n_species = nrow(d), slope = cf[1], se = cf[2], pval = cf[4],
           lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
}

cont <- map_dfr(c(outcomes_lm, outcomes_bin), function(o)
    bind_rows(cont_fit(o), cont_fit(o, drop_top = TRUE)))
write.csv2(cont, file.path(out_dir, "species_continuous_score.csv"), row.names = FALSE)
cat("\nContinuous: does the abundance-BP slope rise with the genus osmo score?\n")
print(as.data.frame(cont))

pooled_by_group <- res %>%
    filter(group != "intermediate", is.finite(se), se > 0) %>%
    group_by(outcome, group) %>%
    summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)), .groups = "drop") %>%
    mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)))

contrast <- pooled_by_group %>%
    select(outcome, group, pooled, se_pooled) %>%
    pivot_wider(names_from = group, values_from = c(pooled, se_pooled)) %>%
    mutate(diff = pooled_osmoresistant - pooled_osmosensitive,
           se_diff = sqrt(se_pooled_osmoresistant^2 + se_pooled_osmosensitive^2),
           pval_diff = 2 * pnorm(-abs(diff / se_diff)))
write.csv2(pooled_by_group, file.path(out_dir, "pooled_by_group.csv"), row.names = FALSE)
write.csv2(contrast, file.path(out_dir, "resistant_vs_sensitive_contrast.csv"), row.names = FALSE)
cat("\nPooled slope by group:\n"); print(as.data.frame(pooled_by_group))
cat("\nResistant minus sensitive:\n")
print(as.data.frame(contrast %>% select(outcome, pooled_osmoresistant,
                                        pooled_osmosensitive, diff, se_diff, pval_diff)))

lab_dat <- res %>% filter(outcome %in% outcomes_lm) %>%
    group_by(outcome) %>% filter(osmo_score >= 4 | pval < 0.01) %>% ungroup()
fit_lines <- cont %>% filter(spec == "all species", outcome %in% outcomes_lm)

p_cont <- res %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = osmo_score, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0, colour = "grey75", linewidth = 0.3) +
    geom_point(aes(size = 1 / se, colour = prevalence), alpha = 0.85) +
    geom_smooth(aes(weight = 1 / se^2), method = "lm", se = TRUE,
                colour = "#E64B35", fill = "#E64B35", alpha = 0.12, linewidth = 0.6) +
    ggrepel::geom_text_repel(data = lab_dat, aes(label = mp_species), size = 2.2,
                             max.overlaps = 16, segment.colour = "grey70",
                             show.legend = FALSE) +
    geom_text(data = fit_lines, inherit.aes = FALSE,
              aes(x = Inf, y = Inf, label = sprintf("slope %+.3f  p = %.2f", slope, pval)),
              hjust = 1.05, vjust = 1.6, size = 2.7, colour = "#E64B35") +
    facet_wrap(~ outcome, scales = "free_y") +
    scale_colour_viridis_c(option = "mako", direction = -1, end = 0.85,
                           labels = scales::label_percent(accuracy = 1),
                           name = "Prevalence",
                           guide = guide_colourbar(barwidth = 10, barheight = 0.5,
                                                   title.position = "top", title.hjust = 0.5)) +
    scale_size_continuous(range = c(0.8, 4), guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    labs(x = "Distinct osmoadaptation mechanisms carried by the genus (of 6)",
         y = "mmHg per log10 relative abundance",
         title = "MetaPhlAn species abundance vs blood pressure, against their genus osmoadaptation score",
         subtitle = paste0(nrow(tested), " species in ", n_distinct(tested$gen_norm),
                           " scored genera, adjusted for age, sex and ethnicity.\n",
                           "Point size = precision, colour = prevalence; red line = ",
                           "inverse-variance weighted fit.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "species_continuous_score.pdf"), p_cont, width = 13, height = 6)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: FOREST PLOTS BY GROUP
# ══════════════════════════════════════════════════════════════════════════════

# Each dichotomous group on its own, species by species, with no meta-regression
# in between. Ordered by the SBP estimate and held in that order across all
# three panels, so a species can be tracked between outcomes. Both groups get
# the identical treatment: the sensitive group is the one the continuous fit in
# section 3 was driven by, so it must not get a more flattering presentation.
forest_for <- function(grp, file, pooled_file) {
    d <- res %>%
        filter(group == grp, outcome %in% outcomes_lm, is.finite(se), se > 0)
    if (nrow(d) == 0) return(NULL)

    ord <- d %>% filter(outcome == "SBP") %>% arrange(estimate) %>% pull(mp_species)
    d <- d %>%
        filter(mp_species %in% ord) %>%
        mutate(mp_species = factor(mp_species, levels = ord),
               lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
               sig = case_when(qval < 0.05 ~ "q < 0.05",
                               pval < 0.05 ~ "p < 0.05",
                               TRUE ~ "ns"))

    pooled <- d %>%
        group_by(outcome) %>%
        summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2),
                  se_pooled = sqrt(1 / sum(1 / se^2)),
                  n_nominal = sum(pval < 0.05), .groups = "drop") %>%
        mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)),
               expected_nominal = 0.05 * k,
               lab = sprintf("pooled %+.3f (p = %.2f)\n%d/%d at p < 0.05 (chance: %.1f)",
                             pooled, pval, n_nominal, k, expected_nominal))
    write.csv2(pooled, file.path(out_dir, pooled_file), row.names = FALSE)
    cat(sprintf("\n%s species only — pooled per outcome:\n", grp))
    print(as.data.frame(pooled %>% select(outcome, k, pooled, se_pooled, pval,
                                          n_nominal, expected_nominal)))
    cat(sprintf("  drawn from %d genera: %s\n", n_distinct(d$mp_genus),
                paste(sort(unique(as.character(d$mp_genus))), collapse = ", ")))

    n_sp <- n_distinct(d$mp_species)
    p <- ggplot(d, aes(x = estimate, y = mp_species)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_vline(data = pooled, aes(xintercept = pooled),
                   colour = "#E64B35", linewidth = 0.5) +
        geom_errorbarh(aes(xmin = lo, xmax = hi, colour = sig), height = 0,
                       linewidth = 0.35) +
        geom_point(aes(colour = sig, size = 1 / se)) +
        geom_label(data = pooled, inherit.aes = FALSE,
                   aes(x = Inf, y = -Inf, label = lab), hjust = 1, vjust = -0.2,
                   size = 2.3, fill = "white", colour = "#E64B35") +
        facet_wrap(~ outcome, scales = "free_x") +
        scale_colour_manual(values = c("ns" = "grey60", "p < 0.05" = "#E64B35",
                                       "q < 0.05" = "#3C5488"), name = NULL) +
        scale_size_continuous(range = c(0.4, 2.2), guide = "none") +
        labs(x = "mmHg per log10 relative abundance", y = NULL,
             title = sprintf("%s species: abundance vs baseline blood pressure", grp),
             subtitle = sprintf(paste0("%d MetaPhlAn species in genera carrying %s distinct ",
                                       "osmoadaptation mechanisms (of 6).\nAdjusted for age, ",
                                       "sex and ethnicity; ordered by the SBP estimate. ",
                                       "Red line = pooled effect."),
                                n_sp,
                                if (grp == "osmoresistant") paste0(">= ", cut_resistant)
                                else paste0("<= ", cut_sensitive))) +
        theme_Publication() +
        theme(axis.text.y = element_text(size = if (n_sp > 60) rel(0.33) else rel(0.7)),
              panel.grid.major.y = element_blank(),
              plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
    ggsave(file.path(out_dir, file), p, width = 13,
           height = max(5, min(17, 1.8 + 0.12 * n_sp)))
    pooled
}

forest_for("osmoresistant", "osmoresistant_species_forest.pdf",
           "osmoresistant_forest_pooled.csv")
forest_for("osmosensitive", "osmosensitive_species_forest.pdf",
           "osmosensitive_forest_pooled.csv")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: IS ETHNICITY ADJUSTMENT REMOVING SALT VARIATION?
# ══════════════════════════════════════════════════════════════════════════════

# Adjusting for ethnicity would be wrong if ethnicity were mainly a proxy for
# salt intake, since that is the exposure's upstream driver. It is not, here:
# the shotgun subcohort holds only two of the six HELIUS groups, and their
# sodium intake is indistinguishable. Ethnicity does predict BP, so it stays in
# the primary model — but both versions are fitted so the choice is visible.
cat("\nEthnic groups in the shotgun subcohort:\n")
print(table(droplevels(factor(df$EthnicityTot))))

sod <- df %>% filter(!is.na(Sodium_g))
if (n_distinct(sod$EthnicityTot) > 1) {
    m_na <- lm(Sodium_g ~ EthnicityTot, data = sod)
    cat(sprintf("Ethnicity -> absolute sodium: R2 = %.4f, p = %.3g (n = %d)\n",
                summary(m_na)$r.squared, anova(m_na)$`Pr(>F)`[1], nrow(sod)))
    print(as.data.frame(sod %>% group_by(EthnicityTot) %>%
                            summarise(n = n(), median_sodium_g = median(Sodium_g),
                                      .groups = "drop")))
}
for (o in outcomes_lm) {
    m <- lm(as.formula(paste(o, "~ EthnicityTot")), data = df)
    cat(sprintf("Ethnicity -> %s: R2 = %.4f, p = %.3g\n", o,
                summary(m)$r.squared, anova(m)$`Pr(>F)`[1]))
}

fit_cov <- function(exposure, outcome, binary, cv) {
    fm <- as.formula(paste(outcome, "~", paste(c(exposure, cv), collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dd, family = binomial) else lm(fm, data = dd),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(key = exposure, outcome = outcome,
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

cov_sets <- list("with ethnicity" = covars,
                 "without ethnicity" = setdiff(covars, "EthnicityTot"))

sens <- imap_dfr(cov_sets, function(cv, nm)
    map_dfr(outcomes_lm, function(o)
        map_dfr(tested$key, ~ fit_cov(.x, o, FALSE, cv))) %>% mutate(spec = nm)) %>%
    left_join(tested %>% select(key, mp_species, osmo_score, group), by = "key")

sens_pool <- sens %>%
    filter(group != "intermediate", is.finite(se), se > 0) %>%
    group_by(spec, outcome, group) %>%
    summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)), .groups = "drop") %>%
    mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)))
write.csv2(sens_pool, file.path(out_dir, "ethnicity_sensitivity.csv"), row.names = FALSE)
cat("\nPooled slope by group, with and without ethnicity:\n")
print(as.data.frame(sens_pool %>% arrange(group, outcome, spec)))

cat("\nCorrelation of per-species estimates across the two models:\n")
print(as.data.frame(sens %>%
    select(key, outcome, spec, estimate) %>%
    pivot_wider(names_from = spec, values_from = estimate) %>%
    group_by(outcome) %>%
    summarise(r = cor(`with ethnicity`, `without ethnicity`),
              max_abs_diff = max(abs(`with ethnicity` - `without ethnicity`)),
              .groups = "drop")))

cat("\nDone.\n")
