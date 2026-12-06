# Change in osmoadaptation gene abundance vs change in BP / cardiometabolic
# outcomes over a median 6.3 years — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: do participants whose osmoadaptation gene abundance RISES between
# visits also show less favourable change in BP / cardiometabolic outcomes?
# Where 3_saltgenes_outcome_change_helius.R asks whether the baseline level
# predicts later change, this asks whether the two changes move together —
# which makes the genes that turned out to be unstable in
# 2_saltgenes_reproducibility_helius.R informative, not a caveat.
#
# Design: one row per participant with both visits sequenced —
#   exposure   = gene_delta = log10(follow-up abundance) - log10(baseline),
#                with baseline log abundance kept as a covariate so the
#                estimate is not driven by regression to the mean
#   outcome    = continuous: lm(fup_y ~ gene_delta + gene_base + base_y + covars)
#                binary:     glm(fup_y ~ gene_delta + gene_base + covars),
#                            restricted to participants without the condition
#                            at baseline (incident cases)
#   covars     = Age + Sex (primary adjustment; the
#                ethnicity-stratified view is 5_/6_..._ethnicity.R)
#   treatment  = continuous BP excludes anyone on antihypertensives at either
#                visit; continuous lipids exclude anyone on lipid-lowering
#                drugs (LLD) at either visit
# FDR is applied once per outcome PANEL — BP, glucose, lipids, adiposity —
# across every gene and every outcome in that panel. See
# scripts/outcome_panels.R for the grouping and why the single outcome was
# the wrong family.
#
# Gene panel: the read-scale detector gate in scripts/profile_detectors.R. For
# an abundance exposure the two error types are not symmetric — a false
# positive mixes another gene's reads into the measurement, while a false
# negative only attenuates it. The gate drops a family when the reads it
# attracts belong to a different family in its paralog group, which is the
# error no stage of the profile pipeline can undo.
#
# The pseudocount and detection filter are computed on BOTH visits pooled, not
# baseline alone as in script 3: a difference between two log abundances is
# only meaningful if both were put on the same scale.

library(tidyverse)
library(ggthemes)
library(ggsci)

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")

# Outcome panels and the per-panel FDR.
source("scripts/outcome_panels.R")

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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_genechange")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD, PAIR & FILTER (same paired cohort as 2_/3_)
# ══════════════════════════════════════════════════════════════════════════════

clin <- helius_clinical() %>%
    mutate(MAP = (SBP + 2 * DBP) / 3,
           timepoint = factor(timepoint, levels = c("baseline", "follow-up")))

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

df <- clin %>% inner_join(genes_wide, by = "sampleID")

cat(sprintf("Matched samples: %d  |  Participants: %d\n", nrow(df), n_distinct(df$ID)))

# ── Drop near-empty gene profiles (same threshold as 1a/1b/2/3) ───────────────
min_genes_detected <- 10
gene_mat_raw <- as.matrix(df[gene_cols_all])
gene_mat_raw[is.na(gene_mat_raw)] <- 0
sample_richness_all <- rowSums(gene_mat_raw > 0)
n_dropped <- sum(sample_richness_all < min_genes_detected)
if (n_dropped > 0) {
    cat(sprintf("Dropping %d sample(s) with <%d/%d genes detected: %s\n",
                n_dropped, min_genes_detected, length(gene_cols_all),
                paste(df$sampleID[sample_richness_all < min_genes_detected], collapse = ", ")))
    df <- df[sample_richness_all >= min_genes_detected, ]
}

# ── Keep only participants sequenced at both visits ────────────────────────────
paired_ids <- df %>%
    group_by(ID) %>%
    filter(n() == 2, all(c("baseline", "follow-up") %in% as.character(timepoint))) %>%
    pull(ID) %>%
    unique()

df <- df %>% filter(ID %in% paired_ids)
cat(sprintf("Paired participants (both visits sequenced): %d\n", n_distinct(df$ID)))

# ── Gene detection filter — both visits of the paired cohort pooled ───────────
detect_thr <- 0.10
gene_mat_all <- as.matrix(df[gene_cols_all])
gene_mat_all[is.na(gene_mat_all)] <- 0
gene_prev <- colSums(gene_mat_all > 0) / nrow(gene_mat_all)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of paired samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

# ── log10-transform, per-gene pseudocount from BOTH visits pooled ─────────────
gene_mat <- as.matrix(df[gene_keep])
gene_mat[is.na(gene_mat)] <- 0
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)

df <- bind_cols(df, as_tibble(log_mat))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — GENE CHANGE + OUTCOME WIDE-FORMAT SETUP
# ══════════════════════════════════════════════════════════════════════════════

continuous_outcomes <- list(
    SBP   = "Systolic BP (mmHg)",
    DBP   = "Diastolic BP (mmHg)",
    MAP   = "Mean arterial pressure (mmHg)",
    BMI   = "BMI (kg/m2)",
    WHR   = "Waist-hip ratio",
    HbA1c = "HbA1c (%)",
    TC    = "Total cholesterol (mmol/L)",
    HDL   = "HDL cholesterol (mmol/L)",
    LDL   = "LDL cholesterol (mmol/L)",
    Trig  = "Triglycerides (mmol/L)"
)

binary_outcomes <- list(
    HT_BPMed = "Hypertension",
    MetSyn   = "Metabolic syndrome",
    DM       = "Diabetes"
)

# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
continuous_outcomes <- cohort_keep_outcomes(continuous_outcomes)
binary_outcomes     <- cohort_keep_outcomes(binary_outcomes)

outcome_cols <- c(names(continuous_outcomes), names(binary_outcomes))
covars <- c("Age", "Sex", "FUtime")

# gene abundance at each visit -> baseline level + change, one row per participant
gene_base <- df %>%
    filter(timepoint == "baseline") %>%
    select(ID, starts_with("log_")) %>%
    rename_with(~ str_replace(., "^log_", "gbase_"), starts_with("log_"))

gene_fup <- df %>%
    filter(timepoint == "follow-up") %>%
    select(ID, starts_with("log_")) %>%
    rename_with(~ str_replace(., "^log_", "gfup_"), starts_with("log_"))

gene_change <- gene_base %>% inner_join(gene_fup, by = "ID")
for (g in gene_keep) {
    gene_change[[paste0("gdelta_", g)]] <-
        gene_change[[paste0("gfup_", g)]] - gene_change[[paste0("gbase_", g)]]
}
gene_change <- gene_change %>% select(ID, starts_with("gbase_"), starts_with("gdelta_"))

base_wide <- df %>%
    filter(timepoint == "baseline") %>%
    select(ID, all_of(covars), AntiHT, LLD, all_of(outcome_cols)) %>%
    rename_with(~ paste0("base_", .), c(AntiHT, LLD, all_of(outcome_cols)))

fup_wide <- df %>%
    filter(timepoint == "follow-up") %>%
    select(ID, AntiHT, LLD, all_of(outcome_cols)) %>%
    rename_with(~ paste0("fup_", .), c(AntiHT, LLD, all_of(outcome_cols)))

wide <- base_wide %>%
    inner_join(fup_wide, by = "ID") %>%
    inner_join(gene_change, by = "ID")

cat(sprintf("Analysis sample (paired, gene panel derived): %d participants\n", nrow(wide)))

# Antihypertensive medication suppresses measured BP, so people on it at
# EITHER visit are excluded from the continuous BP outcomes — same rule as
# script 3. Not applied to HT_BPMed, whose "Yes" case should include the treated.
bp_outcomes <- c("SBP", "DBP", "MAP")

# The same rule for lipids. Starting a lipid-lowering drug between visits
# lowers LDL by about 1.5 mmol/L, which swamps the natural change.
lipid_outcomes <- c("TC", "HDL", "LDL", "Trig")
cat(sprintf("Lipid outcomes: %d of %d participants off lipid-lowering drugs at both visits\n",
            sum(wide$base_LLD == "No" & wide$fup_LLD == "No", na.rm = TRUE), nrow(wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — MODELS
# ══════════════════════════════════════════════════════════════════════════════

# key term throughout: x = gene_delta (change in log10 abundance)
fit_gene_change_model <- function(wide, gene, outcome, binary) {
    base_col  <- paste0("base_", outcome)
    fup_col   <- paste0("fup_", outcome)
    delta_col <- paste0("gdelta_", gene)
    gbase_col <- paste0("gbase_", gene)

    if (binary) {
        d <- wide %>%
            filter(.data[[base_col]] == "No") %>%
            transmute(x = .data[[delta_col]], x_base = .data[[gbase_col]],
                      y = .data[[fup_col]], across(all_of(covars))) %>%
            drop_na()
        if (nrow(d) < 20 || n_distinct(d$y) < 2) return(NULL)
        p_col <- "Pr(>|z|)"
        fit <- tryCatch(glm(y ~ x + x_base + Age + Sex + FUtime,
                            data = d, family = binomial),
                        error = function(e) NULL)
    } else {
        d <- wide
        if (outcome %in% bp_outcomes) d <- d %>% filter(base_AntiHT == "No", fup_AntiHT == "No")
        if (outcome %in% lipid_outcomes) d <- d %>% filter(base_LLD == "No", fup_LLD == "No")
        d <- d %>%
            transmute(x = .data[[delta_col]], x_base = .data[[gbase_col]],
                      y = .data[[fup_col]], y_base = .data[[base_col]],
                      across(all_of(covars))) %>%
            drop_na()
        if (nrow(d) < 20) return(NULL)
        p_col <- "Pr(>|t|)"
        fit <- tryCatch(lm(y ~ x + x_base + y_base + Age + Sex + FUtime, data = d),
                        error = function(e) NULL)
    }
    if (is.null(fit)) return(NULL)

    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) return(NULL)
    r <- grep("^x$", rownames(coef_tab))
    if (length(r) == 0) return(NULL)

    est <- coef_tab[r, "Estimate"]
    se  <- coef_tab[r, "Std. Error"]

    tibble(
        outcome  = outcome,
        n        = nrow(d),
        estimate = round(est, 4),
        se       = round(se, 4),
        ci_low   = round(est - 1.96 * se, 4),
        ci_high  = round(est + 1.96 * se, 4),
        or       = if (binary) round(exp(est), 4) else NA_real_,
        or_low   = if (binary) round(exp(est - 1.96 * se), 4) else NA_real_,
        or_high  = if (binary) round(exp(est + 1.96 * se), 4) else NA_real_,
        pval     = round(coef_tab[r, p_col], 5)
    )
}

run_outcome <- function(outcome, label, binary) {
    cat(sprintf("\n[%s] Running %s per gene (%d genes)...\n",
                outcome, if (binary) "incident glm" else "ANCOVA lm", length(gene_keep)))

    res <- bind_rows(lapply(gene_keep, function(g)
        fit_gene_change_model(wide, g, outcome, binary) %>%
            {if (!is.null(.)) mutate(., gene = g) else NULL}
    ))

    if (nrow(res) == 0) {
        cat("  No models fitted — skipping\n")
        return(invisible(NULL))
    }

    # The FDR family is the outcome panel, so correction waits until every
    # outcome has been fitted — see scripts/outcome_panels.R. The per-outcome
    # CSVs are written from the corrected table, below.
    res <- res %>% arrange(pval)

    cat(sprintf("[%s] Modelled genes: %d / %d | n range: %d-%d | nominal p < 0.05: %d\n",
                outcome, nrow(res), length(gene_keep), min(res$n), max(res$n),
                sum(res$pval < 0.05, na.rm = TRUE)))

    res
}

all_results <- list()
for (o in names(continuous_outcomes)) all_results[[o]] <- run_outcome(o, continuous_outcomes[[o]], binary = FALSE)
for (o in names(binary_outcomes))     all_results[[o]] <- run_outcome(o, binary_outcomes[[o]],     binary = TRUE)

res_combined <- bind_rows(all_results) %>%
    add_outcome_panel() %>%
    panel_fdr() %>%
    arrange(panel, pval)

cat("\n=== FDR within each outcome panel ===\n")
report_panel_fdr(res_combined)

# Per-outcome CSVs carry the same panel-corrected q, so there is one q per test
# in the whole results tree.
for (o in unique(as.character(res_combined$outcome))) {
    write.csv2(res_combined %>% filter(as.character(outcome) == o),
               file.path(out_dir, sprintf("lm_%s.csv", o)), row.names = FALSE)
}
all_results <- split(res_combined, as.character(res_combined$outcome))

write.csv2(res_combined, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d gene x outcome models\n", nrow(res_combined)))

cat(sprintf("Nominally significant (p < 0.05): %d / %d | FDR-significant (q < 0.05): %d\n",
            sum(res_combined$pval < 0.05, na.rm = TRUE), nrow(res_combined),
            sum(res_combined$qval < 0.05, na.rm = TRUE)))
