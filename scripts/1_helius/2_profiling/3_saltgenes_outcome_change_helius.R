# Baseline osmoadaptation gene abundance vs change in BP / cardiometabolic
# outcomes over a median 6.3 years — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: does a participant's baseline gut-microbiome osmoadaptation gene
# abundance predict how their BP / cardiometabolic profile changes by
# follow-up — a prospective complement to 1a/1b's cross-sectional
# associations, testing whether baseline gene abundance precedes more/less
# favourable change, and not merely co-occurring with the outcome at a
# single visit.
#
# Design: one row per participant with both visits sequenced (same paired
# cohort as 2_saltgenes_reproducibility_helius.R) —
#   predictor  = baseline log10 gene abundance (RPKM-like), same
#                osmoadaptation gene panel as 1a/1b
#   continuous outcomes: lm(followup_y ~ x + baseline_y + Age + Sex) — an
#     ANCOVA on the follow-up value, adjusting for the participant's own
#     baseline value. This is algebraically identical to
#     regressing the raw change score (followup_y - baseline_y) on the same
#     covariates (the coefficient on x, its SE and p-value come out
#     identical either way), but avoids the regression-to-the-mean pitfall
#     of an *unadjusted* raw change score, where participants who started
#     high tend to fall regardless of any real association with the
#     predictor. Plots show the raw delta for interpretability; the model
#     itself is the ANCOVA form.
#   binary outcomes: incident-case design, restricted to participants
#     without the condition at baseline — glm(followup_y ~ x + Age + Sex,
#     family = binomial) — "does baseline gene abundance predict who newly
#     develops the condition by follow-up".
#   Age is the participant's baseline value throughout.
#
# Gene panel: detection filter (>=10% of samples) applied within the
# baseline visit of the paired cohort, independently re-derived here (same
# convention as 1a/1b/2, not reused from any of them).
#
# Outcomes: SBP, DBP, MAP, BMI, WHR, HbA1c, TC, HDL, LDL, Trig (continuous);
# HT_BPMed, MetSyn, DM (binary, incident). CVD excluded — too few cases to
# power a per-gene test (same as 1a/1b). For SBP/DBP/MAP specifically,
# participants on antihypertensive medication at either visit are excluded
# (see bp_outcomes / fit_gene_change_model below) — not from HT_BPMed.
# For TC/HDL/LDL/Trig, participants on lipid-lowering drugs at either visit
# are excluded the same way.
# FDR is applied once per outcome PANEL — BP, glucose, lipids, adiposity —
# across every gene and every outcome in that panel. See
# scripts/outcome_panels.R for the grouping and why the single outcome was
# the wrong family.

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)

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

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_change")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD, PAIR & FILTER (same paired cohort as 2_..._reproducibility)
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

# ── Drop near-empty gene profiles (same threshold as 1a/1b/2) ──────────────────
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

df_base <- df %>% filter(timepoint == "baseline")

# ── Gene prevalence filter — baseline visit of the paired cohort ───────────────
# (predictor is baseline abundance, so the panel is defined on baseline data,
# not pooled across visits like script 2)
detect_thr <- 0.10
gene_mat_all <- as.matrix(df_base[gene_cols_all])
gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of baseline samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

# ── log10-transform baseline abundance — per-gene pseudocount, same convention
#    as 1a/1b/2 ─────────────────────────────────────────────────────────────
gene_mat <- as.matrix(df_base[gene_keep])
gene_mat[is.na(gene_mat)] <- 0
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)

df_base <- bind_cols(df_base, as_tibble(log_mat))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — OUTCOME / WIDE-FORMAT SETUP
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
    HT_BPMed  = "Hypertension",
    MetSyn = "Metabolic syndrome",
    DM     = "Diabetes"
)

# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
continuous_outcomes <- cohort_keep_outcomes(continuous_outcomes)
binary_outcomes     <- cohort_keep_outcomes(binary_outcomes)

outcome_cols <- c(names(continuous_outcomes), names(binary_outcomes))

base_wide <- df_base %>%
    select(ID, Age, Sex, FUtime, AntiHT, LLD, all_of(outcome_cols), starts_with("log_")) %>%
    rename_with(~ paste0("base_", .), c(AntiHT, LLD, all_of(outcome_cols)))

fup_wide <- df %>%
    filter(timepoint == "follow-up") %>%
    select(ID, AntiHT, LLD, all_of(outcome_cols)) %>%
    rename_with(~ paste0("fup_", .), c(AntiHT, LLD, all_of(outcome_cols)))

wide <- base_wide %>% inner_join(fup_wide, by = "ID")

cat(sprintf("Analysis sample (paired, gene panel derived): %d participants\n", nrow(wide)))

# Antihypertensive medication suppresses measured BP, so people on it at
# EITHER visit are excluded from the continuous BP outcomes specifically —
# both the baseline and follow-up value need to be unmedicated for a
# change score to reflect natural BP change. Not applied to HT_BPMed, whose
# "Yes" case is meant to include people who are being treated for it.
bp_outcomes <- c("SBP", "DBP", "MAP")

# The same rule for lipids and lipid-lowering drugs (LLD): starting one between
# visits lowers LDL by about 1.5 mmol/L, which swamps the natural change.
lipid_outcomes <- c("TC", "HDL", "LDL", "Trig")
cat(sprintf("Lipid outcomes: %d of %d participants off lipid-lowering drugs at both visits\n",
            sum(wide$base_LLD == "No" & wide$fup_LLD == "No", na.rm = TRUE), nrow(wide)))

# model: continuous -> lm(fup_y ~ x + base_y + Age + Sex), ANCOVA
#        binary     -> glm(fup_y ~ x + Age + Sex, binomial),
#                       restricted to base_y == "No" (incident cases only)
# key term throughout: x
fit_gene_change_model <- function(wide, gene_col, outcome, binary) {
    base_col <- paste0("base_", outcome)
    fup_col  <- paste0("fup_", outcome)

    if (binary) {
        d <- wide %>%
            filter(.data[[base_col]] == "No") %>%
            transmute(x = .data[[gene_col]], y = .data[[fup_col]], Age, Sex, FUtime) %>%
            drop_na()
        if (nrow(d) < 20 || n_distinct(d$y) < 2) return(NULL)
        p_col <- "Pr(>|z|)"
        fit <- tryCatch(glm(y ~ x + Age + Sex + FUtime, data = d, family = binomial),
                         error = function(e) NULL)
    } else {
        d <- wide
        if (outcome %in% bp_outcomes) d <- d %>% filter(base_AntiHT == "No", fup_AntiHT == "No")
        if (outcome %in% lipid_outcomes) d <- d %>% filter(base_LLD == "No", fup_LLD == "No")
        d <- d %>%
            transmute(x = .data[[gene_col]], y = .data[[fup_col]], y_base = .data[[base_col]],
                       Age, Sex, FUtime) %>%
            drop_na()
        if (nrow(d) < 20) return(NULL)
        p_col <- "Pr(>|t|)"
        fit <- tryCatch(lm(y ~ x + y_base + Age + Sex + FUtime, data = d),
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
        fit_gene_change_model(wide, paste0("log_", g), outcome, binary) %>%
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

    cat(sprintf("[%s] Modelled genes: %d / %d | nominal p < 0.05: %d\n",
                outcome, nrow(res), length(gene_keep),
                sum(res$pval < 0.05, na.rm = TRUE)))

    res
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — RUN ALL OUTCOMES
# ══════════════════════════════════════════════════════════════════════════════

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
               sprintf(file.path(out_dir, "lm_%s.csv"), o), row.names = FALSE)
}
all_results <- split(res_combined, as.character(res_combined$outcome))

write.csv2(res_combined, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res_combined)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# Continuous outcomes: scatter of baseline log10 gene abundance vs the raw
# change (follow-up - baseline) — shown for interpretability, even though
# the underlying model is the ANCOVA form (Section 2). Binary outcomes:
# boxplot of incident Yes/No vs baseline gene abundance, among participants
# free of the condition at baseline. Only significant (p<0.05) genes are
# plotted, split by direction (same convention as 1a/1b).

make_scatter <- function(wide, gene, outcome, label, pval) {
    d <- wide %>%
        transmute(x     = .data[[paste0("log_", gene)]],
                  delta = .data[[paste0("fup_", outcome)]] - .data[[paste0("base_", outcome)]]) %>%
        filter(!is.na(x), !is.na(delta))

    ggplot(d, aes(x = x, y = delta)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.2, alpha = 0.6) +
        labs(title = gene, subtitle = sprintf("%s | p = %s (ANCOVA, adj. for baseline value)", label, fmt_p(pval)),
             x = "Baseline log10 gene abundance", y = sprintf("Change in %s (follow-up - baseline)", label)) +
        theme_Publication()
}

make_box <- function(wide, gene, outcome, label, pval) {
    d <- wide %>%
        filter(.data[[paste0("base_", outcome)]] == "No") %>%
        transmute(x = .data[[paste0("log_", gene)]], incident = .data[[paste0("fup_", outcome)]]) %>%
        filter(!is.na(x), !is.na(incident))

    ggplot(d, aes(x = incident, y = x)) +
        geom_boxplot(aes(fill = incident), alpha = 0.45, outlier.shape = NA, width = 0.55) +
        geom_jitter(width = 0.12, size = 1.2, alpha = 0.6, colour = "grey30") +
        scale_fill_manual(values = c("No" = "#1F77B4FF", "Yes" = "#FF7F0EFF"), guide = "none") +
        labs(title = gene, subtitle = sprintf("Incident %s | p = %s", label, fmt_p(pval)),
             x = sprintf("Incident %s by follow-up", label), y = "Baseline log10 gene abundance") +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 4, height = nr * 4, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

plot_outcome <- function(outcome, label, binary) {
    res <- all_results[[outcome]]
    if (is.null(res) || nrow(res) == 0) return(invisible(NULL))

    plot_fn <- if (binary) make_box else make_scatter
    sig_up   <- res %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
    sig_down <- res %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)

    if (nrow(sig_up) > 0) {
        plist <- lapply(seq_len(nrow(sig_up)), function(i)
            plot_fn(wide, sig_up$gene[i], outcome, label, sig_up$pval[i]))
        arrange_and_save(plist,
            sprintf(file.path(out_dir, "plots_%s_positive.pdf"), outcome))
    }
    if (nrow(sig_down) > 0) {
        plist <- lapply(seq_len(nrow(sig_down)), function(i)
            plot_fn(wide, sig_down$gene[i], outcome, label, sig_down$pval[i]))
        arrange_and_save(plist,
            sprintf(file.path(out_dir, "plots_%s_negative.pdf"), outcome))
    }
    cat(sprintf("[%s] Plotted — positive: %d, negative: %d\n", outcome, nrow(sig_up), nrow(sig_down)))
}

for (o in names(continuous_outcomes)) plot_outcome(o, continuous_outcomes[[o]], binary = FALSE)
for (o in names(binary_outcomes))     plot_outcome(o, binary_outcomes[[o]],     binary = TRUE)

message(sprintf("\nDone. Results written to %s/", out_dir))
