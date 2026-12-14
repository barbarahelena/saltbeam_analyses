# Osmotolerant and osmosensitive gene sums, and their ratio, vs BP and
# cardiometabolic outcomes — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: the public-metagenome analysis scores each sample by how much of
# its osmoadaptation gene content is of the osmotolerant or the osmosensitive
# kind (scripts/nacl_scores.R). Do those scores associate with BP,
# cardiometabolic outcomes and sodium intake in HELIUS, at each visit and in
# their change between visits?
#
# Scores: the five of scripts/nacl_scores.R, on all 22 genes the v11 profile
# reports (no detector gate beyond the release, no omnipresence filter, no
# per-gene detection filter: the sums are defined on the full set, as in the
# public analysis). Analysis scale: log10 sums, log2 ratio, then z-scored, so
# every estimate is per SD of the score.
#
# Depth: samples with fewer than 2M profiled reads are dropped (the public
# rule). The run capped profiling at 10M reads and 946 of 952 samples reach the
# cap, so depth is not a covariate.
#
# A. Cross-sectional, baseline and follow-up separately
#    Spearman rho, score vs outcome (unadjusted), and
#    lm(y ~ score + Age + Sex) / glm(binomial) for the binary outcomes.
#    Continuous BP excludes antihypertensive users (as 1a/1b).
#    Sodium intake (FFQ, mg/1000 kcal; baseline, Dutch and Surinamese only,
#    plausible energy reporters as in script 7) is a separate family: it is
#    an exposure, so its rho is reported on its own. The sodium sensitivity
#    scores (nacl_sodium_sens_cols) are added there, with their own FDR.
#
# B. Change on change, participants sequenced at both visits
#    Spearman rho, delta score vs delta outcome (continuous outcomes), and
#    lm(fup_y ~ delta_score + base_score + base_y + Age + Sex + FUtime) /
#    incident glm for the binary outcomes (as script 8). BP excludes anyone
#    on antihypertensives at either visit, lipids anyone on lipid-lowering
#    drugs at either visit.
#
# FDR: per outcome PANEL (scripts/outcome_panels.R), separately for each
# timepoint/analysis and for Spearman vs the adjusted model, across the five
# scores and the panel's outcomes.
#
# Cohort: SALTBEAM_HELIUS_COHORT (all / nodm / nodrugs), see
# scripts/helius_cohort.R.

library(tidyverse)
library(ggthemes)

source("scripts/profile_detectors.R")
source("scripts/outcome_panels.R")
source("scripts/nacl_scores.R")

theme_Publication <- function(base_size = 12, base_family = "sans") {
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.9), hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.7)),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background  = element_rect(colour = NA, fill = NA),
            panel.border     = element_rect(colour = NA),
            axis.title       = element_text(face = "bold", size = rel(0.8)),
            axis.line        = element_blank(),
            panel.grid       = element_blank(),
            legend.position  = "bottom",
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

out_dir <- cohort_out("results/1_helius/2_profiling/nacl_scores_helius")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_reads <- 2e6

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — SCORES PER SAMPLE
# ══════════════════════════════════════════════════════════════════════════════

rpm_long <- read_profile_counts("HELIUS")
raw_long <- read_profile_counts("HELIUS", unit = "raw")
depth <- inner_join(rpm_long, raw_long, by = c("gene", "sampleID")) %>%
    filter(raw > 0, rpm > 0) %>%
    group_by(sampleID) %>%
    summarise(reads_profiled = median(raw / rpm * 1e6), .groups = "drop")

genes_wide <- rpm_long %>% pivot_wider(names_from = gene, values_from = rpm)
genes <- setdiff(names(genes_wide), "sampleID")
sets  <- report_nacl_sets(nacl_gene_sets(genes))
write.csv2(sets, file.path(out_dir, "nacl_gene_sets.csv"), row.names = FALSE)

shallow <- depth$sampleID[depth$reads_profiled < min_reads]
cat(sprintf("Samples dropped for < %.0fM profiled reads: %d\n", min_reads / 1e6, length(shallow)))

scores <- genes_wide %>%
    filter(!sampleID %in% shallow) %>%
    add_nacl_scores(genes, sets) %>%
    select(sampleID, all_of(c(nacl_score_cols, nacl_sodium_sens_cols))) %>%
    left_join(depth, by = "sampleID")

clin <- helius_clinical() %>%
    mutate(MAP = (SBP + 2 * DBP) / 3,
           sodium_d = if_else(between(TotalCalories, if_else(Sex == "Female", 500, 800),
                                      if_else(Sex == "Female", 3500, 4000)),
                              Sodium_g * 1e6 / TotalCalories, NA_real_))

df <- clin %>%
    inner_join(scores, by = "sampleID") %>%
    nacl_to_log() %>%                 # one pseudocount across both visits
    group_by(timepoint) %>%
    mutate(across(all_of(c(nacl_score_cols, nacl_sodium_sens_cols)), ~ as.numeric(scale(.x)),
                  .names = "{.col}_z")) %>%
    ungroup()

cat(sprintf("Samples with scores and clinical data: %d (%s)\n", nrow(df),
            paste(names(table(df$timepoint)), table(df$timepoint), sep = " ", collapse = ", ")))

write.csv2(df %>% select(ID, sampleID, timepoint, reads_profiled,
                         all_of(c(nacl_score_cols, nacl_sodium_sens_cols))),
           file.path(out_dir, "scores_per_sample.csv"), row.names = FALSE)

cat("\nScore medians (log scale) by timepoint:\n")
print(df %>% group_by(timepoint) %>%
          summarise(across(all_of(nacl_score_cols), ~ round(median(.x), 3))), width = Inf)

cat("\nSpearman between scores (baseline):\n")
print(round(cor(df %>% filter(timepoint == "baseline") %>% select(all_of(nacl_score_cols)),
                method = "spearman"), 2))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — OUTCOMES
# ══════════════════════════════════════════════════════════════════════════════

continuous_outcomes <- cohort_keep_outcomes(list(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR", HbA1c = "HbA1c",
    TC = "TC", HDL = "HDL", LDL = "LDL", Trig = "Trig"))
binary_outcomes <- cohort_keep_outcomes(list(HT_BPMed = "Hypertension", MetSyn = "MetSyn",
                                             DM = "Diabetes"))
bp_outcomes    <- c("SBP", "DBP", "MAP")
lipid_outcomes <- c("TC", "HDL", "LDL", "Trig")

as01 <- function(v) as.integer(as.character(v) == "Yes")

coef_row <- function(fit, term, binary) {
    if (is.null(fit)) return(NULL)
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    ct <- summary(fit)$coefficients
    if (!term %in% rownames(ct)) return(NULL)
    est <- ct[term, "Estimate"]; se <- ct[term, "Std. Error"]
    tibble(estimate = est, se = se, ci_low = est - 1.96 * se, ci_high = est + 1.96 * se,
           or = if (binary) exp(est) else NA_real_, pval = ct[term, p_col])
}

spearman_row <- function(x, y) {
    ok <- complete.cases(x, y)
    if (sum(ok) < 20) return(NULL)
    t <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    tibble(n = sum(ok), rho = unname(t$estimate), pval = t$p.value)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — A. CROSS-SECTIONAL, PER TIMEPOINT
# ══════════════════════════════════════════════════════════════════════════════

cross_one <- function(d, score, outcome, binary) {
    d <- d %>% filter(!is.na(Age), !is.na(Sex))
    if (outcome %in% bp_outcomes) d <- d %>% filter(AntiHT == "No")
    d$x <- d[[paste0(score, "_z")]]
    d$y <- if (binary) as01(d[[outcome]]) else d[[outcome]]
    d <- d %>% filter(!is.na(x), !is.na(y))
    sp <- spearman_row(d$x, d$y)
    fit <- tryCatch(if (binary) glm(y ~ x + Age + Sex, data = d, family = binomial)
                    else lm(y ~ x + Age + Sex, data = d), error = function(e) NULL)
    lmr <- coef_row(fit, "x", binary)
    list(spearman = if (!is.null(sp)) sp %>% mutate(score = score, outcome = outcome),
         lm = if (!is.null(lmr)) lmr %>% mutate(n = nrow(d), score = score, outcome = outcome))
}

outcome_grid <- bind_rows(
    tibble(outcome = names(continuous_outcomes), binary = FALSE),
    tibble(outcome = names(binary_outcomes), binary = TRUE)
)

cross <- map(c("baseline", "follow-up"), function(tp) {
    d <- df %>% filter(timepoint == tp)
    res <- pmap(expand_grid(score = nacl_score_cols, outcome_grid), function(score, outcome, binary)
        cross_one(d, score, outcome, binary))
    list(spearman = map_dfr(res, "spearman") %>% mutate(timepoint = tp),
         lm       = map_dfr(res, "lm") %>% mutate(timepoint = tp))
})

sp_cross <- map_dfr(cross, "spearman") %>%
    add_outcome_panel() %>% panel_fdr(within = "timepoint")
lm_cross <- map_dfr(cross, "lm") %>%
    add_outcome_panel() %>% panel_fdr(within = "timepoint")

# Sodium intake: one family of its own across the five scores; the sodium
# sensitivity scores get their own FDR.
sp_sodium <- map_dfr(c(nacl_score_cols, nacl_sodium_sens_cols), function(s) {
    d <- df %>% filter(timepoint == "baseline")
    spearman_row(d[[paste0(s, "_z")]], d$sodium_d) %>% mutate(score = s)
}) %>%
    mutate(outcome = "sodium_d", timepoint = "baseline",
           sensitivity = score %in% nacl_sodium_sens_cols) %>%
    group_by(sensitivity) %>% mutate(qval = p.adjust(pval, "fdr")) %>% ungroup()

write.csv2(sp_cross, file.path(out_dir, "spearman_cross_sectional.csv"), row.names = FALSE)
write.csv2(lm_cross, file.path(out_dir, "lm_cross_sectional.csv"), row.names = FALSE)
write.csv2(sp_sodium, file.path(out_dir, "spearman_sodium_intake.csv"), row.names = FALSE)

cat("\n=== Cross-sectional, Spearman ===\n")
report_panel_fdr(sp_cross, within = "timepoint")
cat("\n=== Cross-sectional, lm(y ~ score + Age + Sex) ===\n")
report_panel_fdr(lm_cross, within = "timepoint")
cat("\nMain scores, adjusted, p < 0.05:\n")
print(as.data.frame(lm_cross %>%
                        filter(score %in% c("nacl_ratio", "nacl_up", "nacl_down"), pval < 0.05) %>%
                        select(timepoint, score, outcome, n, estimate, ci_low, ci_high, or, pval, qval) %>%
                        arrange(timepoint, score, pval)),
      row.names = FALSE, digits = 3)
cat("\nSodium intake (FFQ, mg/1000 kcal), baseline:\n")
print(as.data.frame(sp_sodium %>% select(score, sensitivity, n, rho, pval, qval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — B. CHANGE ON CHANGE
# ══════════════════════════════════════════════════════════════════════════════

outcome_cols <- outcome_grid$outcome
covars <- c("Age", "Sex", "FUtime")

score_log <- df %>% select(ID, timepoint, all_of(nacl_score_cols))
base_s <- score_log %>% filter(timepoint == "baseline") %>% select(-timepoint) %>%
    rename_with(~ paste0("sbase_", .x), -ID)
fup_s  <- score_log %>% filter(timepoint == "follow-up") %>% select(-timepoint) %>%
    rename_with(~ paste0("sfup_", .x), -ID)

base_c <- df %>% filter(timepoint == "baseline") %>%
    select(ID, all_of(covars), AntiHT, LLD, all_of(outcome_cols)) %>%
    rename_with(~ paste0("base_", .x), c(AntiHT, LLD, all_of(outcome_cols)))
fup_c <- df %>% filter(timepoint == "follow-up") %>%
    select(ID, AntiHT, LLD, all_of(outcome_cols)) %>%
    rename_with(~ paste0("fup_", .x), c(AntiHT, LLD, all_of(outcome_cols)))

wide <- base_c %>% inner_join(fup_c, by = "ID") %>%
    inner_join(base_s, by = "ID") %>% inner_join(fup_s, by = "ID")
for (s in nacl_score_cols) {
    delta <- wide[[paste0("sfup_", s)]] - wide[[paste0("sbase_", s)]]
    wide[[paste0("sdelta_", s)]] <- as.numeric(scale(delta))
    wide[[paste0("sbase_", s)]]  <- as.numeric(scale(wide[[paste0("sbase_", s)]]))
}
cat(sprintf("\nParticipants with both visits scored: %d\n", nrow(wide)))

change_one <- function(score, outcome, binary) {
    d <- wide
    if (outcome %in% bp_outcomes)    d <- d %>% filter(base_AntiHT == "No", fup_AntiHT == "No")
    if (outcome %in% lipid_outcomes) d <- d %>% filter(base_LLD == "No", fup_LLD == "No")
    x  <- d[[paste0("sdelta_", score)]]
    xb <- d[[paste0("sbase_", score)]]
    if (binary) {
        d <- tibble(x = x, x_base = xb, y_base = as01(d[[paste0("base_", outcome)]]),
                    y = as01(d[[paste0("fup_", outcome)]]),
                    Age = d$Age, Sex = d$Sex, FUtime = d$FUtime) %>%
            filter(y_base == 0) %>% drop_na()
        if (nrow(d) < 20 || n_distinct(d$y) < 2) return(list())
        fit <- tryCatch(glm(y ~ x + x_base + Age + Sex + FUtime, data = d, family = binomial),
                        error = function(e) NULL)
        sp <- NULL
    } else {
        d <- tibble(x = x, x_base = xb, y = d[[paste0("fup_", outcome)]],
                    y_base = d[[paste0("base_", outcome)]],
                    Age = d$Age, Sex = d$Sex, FUtime = d$FUtime) %>% drop_na()
        if (nrow(d) < 20) return(list())
        fit <- tryCatch(lm(y ~ x + x_base + y_base + Age + Sex + FUtime, data = d),
                        error = function(e) NULL)
        sp <- spearman_row(d$x, d$y - d$y_base)
    }
    lmr <- coef_row(fit, "x", binary)
    list(spearman = if (!is.null(sp)) sp %>% mutate(score = score, outcome = outcome),
         lm = if (!is.null(lmr)) lmr %>% mutate(n = nrow(d), score = score, outcome = outcome))
}

chg <- pmap(expand_grid(score = nacl_score_cols, outcome_grid), function(score, outcome, binary)
    change_one(score, outcome, binary))
sp_change <- map_dfr(chg, "spearman") %>% add_outcome_panel() %>% panel_fdr()
lm_change <- map_dfr(chg, "lm") %>% add_outcome_panel() %>% panel_fdr()

write.csv2(sp_change, file.path(out_dir, "spearman_change.csv"), row.names = FALSE)
write.csv2(lm_change, file.path(out_dir, "lm_change.csv"), row.names = FALSE)

cat("\n=== Change on change, Spearman (delta score vs delta outcome) ===\n")
report_panel_fdr(sp_change)
cat("\n=== Change on change, adjusted ===\n")
report_panel_fdr(lm_change)
cat("\nMain scores, change models, p < 0.05:\n")
print(as.data.frame(lm_change %>%
                        filter(score %in% c("nacl_ratio", "nacl_up", "nacl_down"), pval < 0.05) %>%
                        select(score, outcome, n, estimate, ci_low, ci_high, or, pval, qval) %>%
                        arrange(score, pval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — HEATMAP (Spearman rho, stars from the panel FDR)
# ══════════════════════════════════════════════════════════════════════════════

heat <- bind_rows(
    sp_cross %>% mutate(analysis = paste("Cross-sectional,", timepoint)),
    sp_change %>% mutate(analysis = "Change on change")
) %>%
    mutate(analysis = factor(analysis, levels = c("Cross-sectional, baseline",
                                                  "Cross-sectional, follow-up",
                                                  "Change on change")),
           score = factor(nacl_score_labels[score], levels = rev(nacl_score_labels)))

lim <- max(abs(heat$rho), na.rm = TRUE)
p <- ggplot(heat, aes(outcome, score, fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    panel_sig_layers(size = 3.6) +
    facet_grid(analysis ~ panel, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2E6DA8", mid = "white", high = "#C0392B",
                         limits = c(-lim, lim), name = "Spearman rho") +
    labs(x = NULL, y = NULL,
         title = "Osmotolerant / osmosensitive gene scores vs outcomes — HELIUS",
         subtitle = paste(cohort_tag(),
                          "| stars: FDR within panel and analysis; • nominal p < 0.05")) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "heatmap_nacl_scores_spearman.pdf"), p, width = 11, height = 8)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
