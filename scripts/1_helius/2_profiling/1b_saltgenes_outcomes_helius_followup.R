# Osmoadaptation genes vs blood pressure and cardiometabolic outcomes — HELIUS follow-up
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: cross-sectionally at follow-up (a median 6.3 years after baseline), does gut-microbiome osmoadaptation
# gene abundance associate with BP and other cardiometabolic outcomes in a
# general-population, multi-ethnic cohort?
#
# Design: one row per participant (follow-up visit only, so no repeated
# measures — see 1a_..._baseline.R for the baseline visit) —
#   predictor  = per-gene log10 abundance (RPKM-like), same osmoadaptation
#                gene panel as the SALT-3/BEAM scripts (3_saltgenes_persample.R)
#   outcome    = follow-up BP / cardiometabolic value
#   model      = lm(y ~ x + Age + Sex), adjusted, AND
#                lm(y ~ x), unadjusted — fit on the same complete-case sample
#                as the adjusted model (Age non-missing required either
#                way), so any difference between the two is attributable to
#                adjustment, not a different subsample
#                (glm, family = binomial, for the binary outcomes)
#
# Gene panel: detection filter (>=10% of samples) applied within the
# follow-up sample set, independently re-derived here (not reused from the
# SALT-3/BEAM scripts, since HELIUS is a different cohort with its own
# prevalence structure, and not reused from the baseline script either).
#
# Outcomes: SBP, DBP, MAP (continuous); BMI, WHR, HbA1c, TC, HDL, LDL, Trig
# (continuous); HT_BPMed, MetSyn, DM (binary — diagnosed conditions). CVD is
# excluded — too few cases in this cohort to power a per-gene test.
# FDR is applied once per outcome PANEL per model (adjusted/unadjusted
# counted separately), across every gene and every outcome in that panel.
# The panels are BP, glucose, lipids and adiposity; see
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

# Outcome panels and the per-panel FDR. The 13 outcomes are four constructs,
# and the correction family is the panel, not the single outcome.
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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_followup")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD & MATCH SAMPLES (BASELINE ONLY)
# ══════════════════════════════════════════════════════════════════════════════

clin <- helius_clinical() %>%
    filter(timepoint == "follow-up")

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

df <- clin %>%
    inner_join(genes_wide, by = "sampleID") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

cat(sprintf("Matched follow-up samples: %d\n", nrow(df)))

# ── Drop near-empty gene profiles ──────────────────────────────────────────────
# A handful of samples detect almost none of the 39-gene panel (failed/very
# shallow profile) — a large drop-off from the rest of the cohort, which
# otherwise detects >=20. These aren't biological signal and would otherwise
# show up as extreme low-abundance outliers pulling the regression lines.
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

# ── Gene prevalence filter — within follow-up samples ───────────────────────────
detect_thr <- 0.10
gene_mat_all <- as.matrix(df[gene_cols_all])
gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))
cat("Dropped: ", paste(setdiff(gene_cols_all, gene_keep), collapse = ", "), "\n")

# ── log10-transform — per-gene pseudocount (half that gene's own smallest
#    observed non-zero RPKM), same convention as 3_saltgenes_persample.R ──────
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
# SECTION 2 — OUTCOME / MODEL SETUP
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

# Antihypertensive medication suppresses measured BP, so people on it are
# excluded from the continuous BP outcomes specifically — not from HT_BPMed,
# whose "Yes" case is meant to include people who are being treated for it.
bp_outcomes <- c("SBP", "DBP", "MAP")

# model: y ~ x + Age + Sex (adjusted) or y ~ x (unadjusted) ;
# key term: x. Both variants use the same complete-case filter (Age
# non-missing) even when unadjusted, so n matches across the two and any
# difference is due to adjustment, not a different subsample.
fit_gene_model <- function(df, gene_col, outcome, binary, adjust = TRUE) {
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    df$y  <- df[[outcome]]
    df$x  <- df[[gene_col]]
    df    <- df %>% filter(!is.na(y), !is.na(x), !is.na(Age), !is.na(Sex))
    if (outcome %in% bp_outcomes) df <- df %>% filter(AntiHT == "No")
    if (nrow(df) < 20) return(NULL)

    form <- if (adjust) y ~ x + Age + Sex else y ~ x
    fit <- tryCatch(
        if (binary) {
            glm(form, data = df, family = binomial)
        } else {
            lm(form, data = df)
        },
        error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)

    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) return(NULL)
    r <- grep("^x$", rownames(coef_tab))
    if (length(r) == 0) return(NULL)

    est <- coef_tab[r, "Estimate"]
    se  <- coef_tab[r, "Std. Error"]

    tibble(
        gene     = gene_col,
        outcome  = outcome,
        model    = if (adjust) "adjusted" else "unadjusted",
        n        = nrow(df),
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
    cat(sprintf("\n[%s] Running %s per gene (%d genes; adjusted + unadjusted)...\n",
                outcome, if (binary) "glm" else "lm", length(gene_keep)))

    res <- bind_rows(lapply(gene_keep, function(g)
        bind_rows(
            fit_gene_model(df, paste0("log_", g), outcome, binary, adjust = TRUE),
            fit_gene_model(df, paste0("log_", g), outcome, binary, adjust = FALSE)
        ) %>% {if (nrow(.) > 0) mutate(., gene = g) else NULL}
    ))

    if (nrow(res) == 0) {
        cat("  No models fitted — skipping\n")
        return(invisible(NULL))
    }

    # The FDR family is the outcome panel, so correction waits until every
    # outcome has been fitted — see scripts/outcome_panels.R. Both the
    # combined and the per-outcome CSVs are written after it, in Section 3.
    res <- res %>% arrange(model, pval)

    for (m in c("adjusted", "unadjusted")) {
        rm <- res %>% filter(model == m)
        cat(sprintf("[%s/%s] Modelled genes: %d / %d | nominal p < 0.05: %d\n",
                    outcome, m, nrow(rm), length(gene_keep),
                    sum(rm$pval < 0.05, na.rm = TRUE)))
    }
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
    panel_fdr(within = "model") %>%
    arrange(panel, model, pval)

cat("\n=== FDR within each outcome panel, adjusted and unadjusted separately ===\n")
report_panel_fdr(res_combined, within = "model")

write.csv2(res_combined, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res_combined)))

# Per-outcome CSVs carry the same panel-corrected q, so there is one q per test
# in the whole results tree.
for (o in unique(as.character(res_combined$outcome))) {
    write.csv2(res_combined %>% filter(as.character(outcome) == o),
               sprintf(file.path(out_dir, "lm_%s.csv"), o),
               row.names = FALSE)
}
all_results <- split(res_combined, as.character(res_combined$outcome))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# Continuous outcomes: scatter. Binary outcomes: boxplot (Yes/No). Only
# significant (p<0.05) genes are plotted, split by direction (same
# convention as 3_saltgenes_persample.R). Adjusted model only — the
# unadjusted results are summarised separately in the heatmap
# (1c_saltgenes_outcomes_helius_heatmap.R), not re-plotted per gene here.

make_scatter <- function(df, gene, outcome, label, pval) {
    df$x <- df[[paste0("log_", gene)]]
    df$y <- df[[outcome]]
    df   <- df %>% filter(!is.na(x), !is.na(y))

    ggplot(df, aes(x = x, y = y)) +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.2, alpha = 0.6) +
        labs(title = gene, subtitle = sprintf("%s | p = %s", label, fmt_p(pval)),
             x = "log10 gene abundance", y = label) +
        theme_Publication()
}

make_box <- function(df, gene, outcome, label, pval) {
    df$x <- df[[paste0("log_", gene)]]
    df$y <- df[[outcome]]
    df   <- df %>% filter(!is.na(x), !is.na(y))

    ggplot(df, aes(x = y, y = x)) +
        geom_boxplot(aes(fill = y), alpha = 0.45, outlier.shape = NA, width = 0.55) +
        geom_jitter(width = 0.12, size = 1.2, alpha = 0.6, colour = "grey30") +
        scale_fill_manual(values = c("No" = "#1F77B4FF", "Yes" = "#FF7F0EFF"), guide = "none") +
        labs(title = gene, subtitle = sprintf("%s | p = %s", label, fmt_p(pval)),
             x = label, y = "log10 gene abundance") +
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
    res <- res %>% filter(model == "adjusted")

    plot_fn <- if (binary) make_box else make_scatter
    sig_up   <- res %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
    sig_down <- res %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)

    if (nrow(sig_up) > 0) {
        plist <- lapply(seq_len(nrow(sig_up)), function(i)
            plot_fn(df, sig_up$gene[i], outcome, label, sig_up$pval[i]))
        arrange_and_save(plist,
            sprintf(file.path(out_dir, "plots_%s_positive.pdf"), outcome))
    }
    if (nrow(sig_down) > 0) {
        plist <- lapply(seq_len(nrow(sig_down)), function(i)
            plot_fn(df, sig_down$gene[i], outcome, label, sig_down$pval[i]))
        arrange_and_save(plist,
            sprintf(file.path(out_dir, "plots_%s_negative.pdf"), outcome))
    }
    cat(sprintf("[%s] Plotted — positive: %d, negative: %d\n", outcome, nrow(sig_up), nrow(sig_down)))
}

for (o in names(continuous_outcomes)) plot_outcome(o, continuous_outcomes[[o]], binary = FALSE)
for (o in names(binary_outcomes))     plot_outcome(o, binary_outcomes[[o]],     binary = TRUE)

message(sprintf("\nDone. Results written to %s/", out_dir))
