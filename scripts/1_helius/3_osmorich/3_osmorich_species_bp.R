# HELIUS — osmoadaptation gene carriage at species rank vs blood pressure
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Species counterpart to 2_osmorich_genera_bp.R. Scores each classifiable
# catalogue species by the number of osmoadaptation families it carries
# (saltgene_carriers_species.csv), matches it to MetaPhlAn by normalised
# Genus_epithet, and regresses baseline BP on log10 species abundance.
#
# Species-rank name matching keeps only the named, prevalent species, so the
# surviving set skews osmo-rich and a rich-versus-poor contrast is not available.
# Richness therefore enters as a continuous second-stage predictor instead:
#   stage 1  per species, y ~ log10(abundance) + Age + Sex + EthnicityTot
#   stage 2  estimate ~ osmo_richness, inverse-variance weighted
#   stage 2b the same with a genus fixed effect, which restricts the slope to
#            within-genus contrasts and so cannot be driven by genus confounding
#
# Outcomes: SBP, DBP, MAP (lm) and HT_BPMed (logistic).
# Prevalence filter: species present in >=10% of baseline samples.
#
# Section 1: Species osmo-richness and the testable set
# Section 2: Stage 1 — per-species models
# Section 3: Stage 2 — does richness predict the association?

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
out_dir      <- "results/1_helius/osmorich_species_bp"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr   <- 0.10
covars       <- c("Age", "Sex", "EthnicityTot")
outcomes_lm  <- c("SBP", "DBP", "MAP")
outcomes_bin <- c("HT_BPMed")

norm_genus   <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))
norm_species <- function(x) paste0(norm_genus(word(x, 1)), "_", str_to_lower(word(x, 2)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SPECIES OSMO-RICHNESS AND THE TESTABLE SET
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_species.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))

panel        <- report_panel(unique(carriers$gene))
n_osmo_panel <- length(panel$core)

sp_scores <- carriers %>%
    filter(classifiable) %>%
    group_by(taxon, genus, family, phylum) %>%
    summarise(n_bins         = first(n_bins),
              osmo_rich      = sum(carrier & gene %in% panel$core),
              osmo_rich_full = sum(carrier & !housekeeping),
              hk_carrier     = sum(carrier & housekeeping),
              .groups = "drop") %>%
    mutate(sp_norm     = norm_species(taxon),
           gen_norm    = norm_genus(genus),
           placeholder = str_detect(word(taxon, 2), "^sp[0-9]+$"))

cat(sprintf("Classifiable catalogue species: %d (%.0f%% sp<digits> placeholders)\n",
            nrow(sp_scores), 100 * mean(sp_scores$placeholder)))

clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

abund <- readRDS("data/HELIUS/shotgun_abundance.RDS")
keep_samples <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep_samples, , drop = FALSE]
cat(sprintf("Baseline participants with abundance data: %d\n", length(keep_samples)))

mp <- tibble(mp_species = colnames(ab),
             sp_norm    = str_to_lower(mp_species),
             prevalence = colMeans(ab > 0, na.rm = TRUE),
             mean_ab    = colMeans(ab, na.rm = TRUE))

# a normalised name can hit more than one MetaPhlAn column; keep the most prevalent
mp_best <- mp %>% group_by(sp_norm) %>% slice_max(prevalence, n = 1, with_ties = FALSE) %>% ungroup()

testable <- sp_scores %>%
    inner_join(mp_best, by = "sp_norm") %>%
    filter(prevalence >= detect_thr) %>%
    mutate(key = make.names(sp_norm))

cat(sprintf("Matched to MetaPhlAn: %d | also prevalence >=%.0f%%: %d\n",
            sum(sp_scores$sp_norm %in% mp_best$sp_norm), detect_thr * 100, nrow(testable)))

band_tab <- testable %>%
    mutate(band = cut(osmo_rich, c(-1, 2, 4, Inf), labels = c("0-2", "3-4", "5+"))) %>%
    count(band, name = "n_species")
write.csv2(band_tab, file.path(out_dir, "testable_richness_bands.csv"), row.names = FALSE)
cat("\nTestable species by richness band (the set skews rich — see header):\n")
print(as.data.frame(band_tab))

write.csv2(testable %>% select(taxon, genus, family, phylum, n_bins, osmo_rich,
                               hk_carrier, mp_species, prevalence, mean_ab) %>%
               arrange(desc(osmo_rich)),
           file.path(out_dir, "osmorich_species_set.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: STAGE 1 — PER-SPECIES MODELS
# ══════════════════════════════════════════════════════════════════════════════

ab_pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2
log_ab <- log10(ab[, testable$mp_species, drop = FALSE] + ab_pseudo)
colnames(log_ab) <- testable$key

df <- clin %>%
    filter(sampleID %in% keep_samples) %>%
    left_join(as_tibble(log_ab, rownames = "sampleID"), by = "sampleID")
cat(sprintf("Model cohort: %d participants, %d species exposures\n", nrow(df), nrow(testable)))

fit_one <- function(dat, exposure, outcome, binary) {
    fm <- as.formula(paste(outcome, "~", paste(c(exposure, covars), collapse = " + ")))
    mod <- if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(outcome = outcome, key = exposure, n = nobs(mod),
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

stage1 <- bind_rows(
    map_dfr(outcomes_lm,  function(o) map_dfr(testable$key, ~ fit_one(df, .x, o, FALSE))),
    map_dfr(outcomes_bin, function(o) map_dfr(testable$key, ~ fit_one(df, .x, o, TRUE)))
) %>%
    left_join(testable %>% select(key, taxon, genus, family, phylum, osmo_rich,
                                  prevalence, mean_ab), by = "key") %>%
    group_by(outcome) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    arrange(outcome, pval)

write.csv2(stage1, file.path(out_dir, "osmorich_species_bp_models.csv"), row.names = FALSE)

cat("\nFDR-significant species-BP associations (q < 0.05):\n")
print(as.data.frame(stage1 %>% filter(qval < 0.05) %>%
                        select(outcome, taxon, osmo_rich, n, estimate, se, pval, qval)))

cat("\nTop 12 by p-value:\n")
print(as.data.frame(stage1 %>% group_by(outcome) %>% slice_min(pval, n = 3) %>% ungroup() %>%
                        select(outcome, taxon, genus, osmo_rich, estimate, se, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: STAGE 2 — DOES RICHNESS PREDICT THE ASSOCIATION?
# ══════════════════════════════════════════════════════════════════════════════

# Signed estimate against richness, inverse-variance weighted. Tested on the
# signed estimate (a directional hypothesis: richer carriers track higher BP)
# and on |z| (richness tracks association strength regardless of direction).
stage2 <- map_dfr(unique(stage1$outcome), function(o) {
    d <- stage1 %>% filter(outcome == o, is.finite(se), se > 0)
    m_signed <- lm(estimate ~ osmo_rich, data = d, weights = 1 / se^2)
    m_absz   <- lm(abs(estimate / se) ~ osmo_rich, data = d)
    gen_ok <- d %>% group_by(genus) %>% filter(n() >= 2, n_distinct(osmo_rich) > 1) %>% ungroup()
    m_within <- if (n_distinct(gen_ok$genus) >= 2) {
        lm(estimate ~ osmo_rich + genus, data = gen_ok, weights = 1 / se^2)
    } else NULL
    bind_rows(
        tibble(outcome = o, spec = "signed estimate ~ richness", n_species = nrow(d),
               slope = coef(summary(m_signed))["osmo_rich", 1],
               se    = coef(summary(m_signed))["osmo_rich", 2],
               pval  = coef(summary(m_signed))["osmo_rich", 4]),
        tibble(outcome = o, spec = "|z| ~ richness", n_species = nrow(d),
               slope = coef(summary(m_absz))["osmo_rich", 1],
               se    = coef(summary(m_absz))["osmo_rich", 2],
               pval  = coef(summary(m_absz))["osmo_rich", 4]),
        if (!is.null(m_within))
            tibble(outcome = o, spec = "signed estimate ~ richness + genus (within-genus)",
                   n_species = nrow(gen_ok),
                   slope = coef(summary(m_within))["osmo_rich", 1],
                   se    = coef(summary(m_within))["osmo_rich", 2],
                   pval  = coef(summary(m_within))["osmo_rich", 4])
    )
})

write.csv2(stage2, file.path(out_dir, "osmorich_species_stage2.csv"), row.names = FALSE)
cat("\nStage 2 — richness as a predictor of the per-species association:\n")
print(as.data.frame(stage2))

p_s2 <- stage1 %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = osmo_rich, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(aes(size = 1 / se, colour = phylum), alpha = 0.7) +
    geom_smooth(aes(weight = 1 / se^2), method = "lm", se = TRUE,
                colour = "black", linewidth = 0.5) +
    facet_wrap(~ outcome, scales = "free_y") +
    scale_colour_npg() +
    labs(x = sprintf("Osmoadaptation families carried (of %d)", n_osmo_panel),
         y = "mmHg per log10 abundance", colour = NULL, size = "Precision (1/SE)",
         title = "Species osmo-richness against its blood-pressure association",
         subtitle = sprintf("%d species, n = %d participants, inverse-variance weighted fit",
                            nrow(testable), nrow(df))) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_species_stage2.pdf"), p_s2, width = 11, height = 5)

p_vol <- stage1 %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = estimate, y = -log10(pval), colour = osmo_rich)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(alpha = 0.8, size = 2) +
    ggrepel::geom_text_repel(data = ~ filter(.x, pval < 0.05),
                             aes(label = taxon), size = 2.4, max.overlaps = 18,
                             show.legend = FALSE) +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_viridis_c(option = "plasma", end = 0.9) +
    labs(x = "mmHg per log10 abundance", y = expression(-log[10](p)),
         colour = "Osmo-richness",
         title = "Species abundance vs baseline blood pressure",
         subtitle = sprintf("adjusted for %s; n = %d", paste(covars, collapse = ", "), nrow(df))) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_species_bp_volcano.pdf"), p_vol, width = 11, height = 5)

cat("\nDone.\n")
