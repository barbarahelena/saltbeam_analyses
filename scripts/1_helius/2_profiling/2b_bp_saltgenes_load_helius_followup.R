# Osmoadaptation gene load vs blood pressure and cardiometabolic outcomes — HELIUS follow-up
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: cross-sectionally at follow-up (a median 6.3 years after baseline), does a participant's total
# gut-microbiome osmoadaptation gene load (or the breadth of the repertoire)
# associate with BP and other cardiometabolic outcomes in a
# general-population, multi-ethnic cohort?
#
# Design: one row per participant (follow-up visit only, so no repeated
# measures — see 2a_..._baseline.R for the baseline visit) —
#   predictors = gene_load     = log10(summed RPKM across the gene panel + pseudocount)
#                                 — total functional abundance ("how much")
#                gene_richness = count of distinct genes detected (>0 RPKM)
#                                 — breadth of the repertoire ("how many")
#   outcome    = follow-up BP / cardiometabolic value
#   model      = lm(y ~ x + Age + Sex)
#                (glm, family = binomial, for the binary outcomes)
#
# Gene panel: the detector gate (profile_gene_gate — omnipresence only;
# paralog_mixed families are kept in since gene_load sums panel-level
# abundance rather than attributing a hit to one specific family), re-derived
# independently here so this script doesn't depend on
# 1b_saltgenes_outcomes_helius_followup.R's in-memory objects. Unlike that
# per-gene script, gene_load/gene_richness sum over the whole gated panel and
# do not apply a further within-cohort prevalence filter.
#
# Outcomes: SBP, DBP, MAP (continuous); BMI, WHR, HbA1c, TC, HDL, LDL, Trig
# (continuous); HT_BPMed, MetSyn, DM, CVD (binary — diagnosed conditions).
# FDR is applied once per predictor, across the 14 outcomes tested (same
# convention as 6_bp_saltgenes_load.R).

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")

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

out_dir <- cohort_out("results/1_helius/2_profiling/bp_saltgenes_helius_followup")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD & MATCH SAMPLES (FOLLOW-UP ONLY), GENE LOAD / RICHNESS
# ══════════════════════════════════════════════════════════════════════════════

clin <- helius_clinical() %>%
    filter(timepoint == "follow-up")

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix, include_paralog_mixed = TRUE)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

df <- clin %>%
    inner_join(genes_wide, by = "sampleID") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

cat(sprintf("Matched follow-up samples: %d\n", nrow(df)))

# ── Drop near-empty gene profiles ──────────────────────────────────────────────
# A handful of samples detect almost none of the 39-gene panel (failed/very
# shallow profile) — a large drop-off from the rest of the cohort, which
# otherwise detects >=20. These aren't biological signal and would otherwise
# collapse gene_load/gene_richness to near-zero, showing up as extreme
# low-abundance outliers pulling the regression lines.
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

# ── Gene load / richness ───────────────────────────────────────────────────────
# No additional within-cohort prevalence filter here: the detector gate above
# (profile_gene_gate) already restricts the panel to attributable,
# non-omnipresent families, and gene_load/gene_richness are meant to summarise
# that whole panel rather than a further, sample-set-dependent subset of it.
gene_keep <- gene_cols_all
gene_mat <- as.matrix(df[gene_keep])
gene_mat[is.na(gene_mat)] <- 0

gene_load_raw <- rowSums(gene_mat)
log_pseudo <- min(gene_load_raw[gene_load_raw > 0]) / 2

df <- df %>%
    mutate(
        gene_load_raw = gene_load_raw,
        gene_load     = log10(gene_load_raw + log_pseudo),
        gene_richness = rowSums(gene_mat > 0)
    )

cat(sprintf("Gene load / richness computed for %d samples (%d genes)\n", nrow(df), length(gene_keep)))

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
    DM     = "Diabetes",
    CVD    = "Cardiovascular disease"
)

predictors <- list(
    gene_load     = "log10 total osmoadaptation gene abundance",
    gene_richness = "Osmoadaptation gene richness, count"
)

# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
continuous_outcomes <- cohort_keep_outcomes(continuous_outcomes)
binary_outcomes     <- cohort_keep_outcomes(binary_outcomes)

outcome_labels <- c(continuous_outcomes, binary_outcomes)
is_binary <- setNames(c(rep(FALSE, length(continuous_outcomes)), rep(TRUE, length(binary_outcomes))),
                      names(outcome_labels))

# Antihypertensive medication suppresses measured BP, so people on it are
# excluded from the continuous BP outcomes specifically — not from HT_BPMed,
# whose "Yes" case is meant to include people who are being treated for it.
bp_outcomes <- c("SBP", "DBP", "MAP")

# model: y ~ x + Age + Sex ; key term: x
fit_pred_model <- function(df, pred, outcome, binary) {
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    df$y  <- df[[outcome]]
    df$x  <- df[[pred]]
    df    <- df %>% filter(!is.na(y), !is.na(x), !is.na(Age), !is.na(Sex))
    if (outcome %in% bp_outcomes) df <- df %>% filter(AntiHT == "No")
    if (nrow(df) < 20) return(NULL)

    fit <- tryCatch(
        if (binary) {
            glm(y ~ x + Age + Sex, data = df, family = binomial)
        } else {
            lm(y ~ x + Age + Sex, data = df)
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
        predictor = pred,
        outcome   = outcome,
        n         = nrow(df),
        estimate  = round(est, 4),
        se        = round(se, 4),
        ci_low    = round(est - 1.96 * se, 4),
        ci_high   = round(est + 1.96 * se, 4),
        or        = if (binary) round(exp(est), 4) else NA_real_,
        or_low    = if (binary) round(exp(est - 1.96 * se), 4) else NA_real_,
        or_high   = if (binary) round(exp(est + 1.96 * se), 4) else NA_real_,
        pval      = round(coef_tab[r, p_col], 5)
    )
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — RUN ALL PREDICTORS x OUTCOMES
# ══════════════════════════════════════════════════════════════════════════════

all_results <- list()

for (pred_name in names(predictors)) {
    cat(sprintf("\nRunning models — predictor: %s...\n", pred_name))

    res <- bind_rows(lapply(names(outcome_labels), function(o)
        fit_pred_model(df, pred_name, o, is_binary[[o]])
    ))

    if (nrow(res) == 0) {
        cat("  No models fitted — skipping\n")
        next
    }

    res <- res %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        arrange(pval)

    all_results[[pred_name]] <- res
    write.csv2(res, sprintf(file.path(out_dir, "lm_%s.csv"), pred_name),
               row.names = FALSE)
    cat(sprintf("  Saved lm_%s.csv — %d outcomes tested, %d significant (p<0.05), %d (q<0.05)\n",
                pred_name, nrow(res), sum(res$pval < 0.05), sum(res$qval < 0.05)))
}

res_combined <- bind_rows(all_results)
write.csv2(res_combined, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res_combined)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# Continuous outcomes: scatter. Binary outcomes: boxplot (Yes/No). One panel
# per predictor, all 14 outcomes together (no split into
# significant/non-significant, same convention as 6_bp_saltgenes_load.R).

make_scatter <- function(df, x_col, x_lab, outcome, label, pval) {
    df$x <- df[[x_col]]
    df$y <- df[[outcome]]
    df   <- df %>% filter(!is.na(x), !is.na(y))

    ggplot(df, aes(x = x, y = y)) +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.2, alpha = 0.6) +
        labs(title = label, subtitle = sprintf("p = %s", fmt_p(pval)),
             x = x_lab, y = label) +
        theme_Publication()
}

make_box <- function(df, x_col, x_lab, outcome, label, pval) {
    df$x <- df[[x_col]]
    df$y <- df[[outcome]]
    df   <- df %>% filter(!is.na(x), !is.na(y))

    ggplot(df, aes(x = y, y = x)) +
        geom_boxplot(aes(fill = y), alpha = 0.45, outlier.shape = NA, width = 0.55) +
        geom_jitter(width = 0.12, size = 1.2, alpha = 0.6, colour = "grey30") +
        scale_fill_manual(values = c("No" = "#1F77B4FF", "Yes" = "#FF7F0EFF"), guide = "none") +
        labs(title = label, subtitle = sprintf("p = %s", fmt_p(pval)),
             x = label, y = x_lab) +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 4.5, height = nr * 4, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

for (pred_name in names(all_results)) {
    res   <- all_results[[pred_name]]
    x_lab <- predictors[[pred_name]]

    plist <- lapply(names(outcome_labels), function(o) {
        row  <- res %>% filter(outcome == o)
        pval <- if (nrow(row) == 1) row$pval else NA_real_
        plot_fn <- if (is_binary[[o]]) make_box else make_scatter
        plot_fn(df, pred_name, x_lab, o, outcome_labels[[o]], pval)
    })

    arrange_and_save(plist,
        sprintf(file.path(out_dir, "plots_%s_all_outcomes.pdf"), pred_name))
    cat(sprintf("Saved: plots_%s_all_outcomes.pdf\n", pred_name))
}

message(sprintf("\nDone. Results written to %s/", out_dir))
