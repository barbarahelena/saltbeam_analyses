# Osmoadaptation gene load vs blood pressure and cardiometabolic outcomes — HELIUS follow-up
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: cross-sectionally at follow-up (~9 years after baseline), does a participant's total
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
#   model      = lm(y ~ x + Age + Sex + EthnicityTot)
#                (glm, family = binomial, for the binary outcomes)
#
# Gene panel: same pooled-detection filter (>=10% of samples) as
# 1b_saltgenes_outcomes_helius_followup.R, re-derived independently here so
# this script doesn't depend on that one's in-memory objects.
#
# Outcomes: SBP, DBP, MAP (continuous); BMI, WHR, HbA1c, TC, HDL, LDL, Trig
# (continuous); HT_BPMed, MetSyn, DM, CVD (binary — diagnosed conditions).
# FDR is applied once per predictor, across the 14 outcomes tested (same
# convention as 6_bp_saltgenes_load.R).

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)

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

dir.create("results/1_helius/bp_saltgenes_helius_followup", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD & MATCH SAMPLES (FOLLOW-UP ONLY), GENE LOAD / RICHNESS
# ══════════════════════════════════════════════════════════════════════════════

clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "follow-up")

genes_wide <- read_tsv("data/HELIUS/profile_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "sampleID", values_to = "value") %>%
    pivot_wider(names_from = gene, values_from = value)

min_precision <- 0.7
genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
genes_low_prec  <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond", family %in% genes_in_matrix, precision < min_precision) %>%
    pull(family)
genes_wide    <- genes_wide %>% select(-all_of(genes_low_prec))
gene_cols_all <- setdiff(names(genes_wide), "sampleID")
cat(sprintf("Dropped %d gene(s) with DIAMOND precision < %.1f: %s\n", length(genes_low_prec),
            min_precision, paste(sort(genes_low_prec), collapse = ", ")))
cat(sprintf("Gene panel after precision filter: %d\n", length(gene_cols_all)))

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

# ── Gene prevalence filter — within follow-up samples ───────────────────────────
detect_thr <- 0.10
gene_mat_all <- as.matrix(df[gene_cols_all])
gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

# ── Gene load / richness ───────────────────────────────────────────────────────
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

outcome_labels <- c(continuous_outcomes, binary_outcomes)
is_binary <- setNames(c(rep(FALSE, length(continuous_outcomes)), rep(TRUE, length(binary_outcomes))),
                      names(outcome_labels))

# Antihypertensive medication suppresses measured BP, so people on it are
# excluded from the continuous BP outcomes specifically — not from HT_BPMed,
# whose "Yes" case is meant to include people who are being treated for it.
bp_outcomes <- c("SBP", "DBP", "MAP")

# model: y ~ x + Age + Sex + EthnicityTot ; key term: x
fit_pred_model <- function(df, pred, outcome, binary) {
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    df$y  <- df[[outcome]]
    df$x  <- df[[pred]]
    df    <- df %>% filter(!is.na(y), !is.na(x), !is.na(Age), !is.na(Sex), !is.na(EthnicityTot))
    if (outcome %in% bp_outcomes) df <- df %>% filter(AntiHT == "No")
    if (nrow(df) < 20) return(NULL)

    fit <- tryCatch(
        if (binary) {
            glm(y ~ x + Age + Sex + EthnicityTot, data = df, family = binomial)
        } else {
            lm(y ~ x + Age + Sex + EthnicityTot, data = df)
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
    write.csv2(res, sprintf("results/1_helius/bp_saltgenes_helius_followup/lm_%s.csv", pred_name),
               row.names = FALSE)
    cat(sprintf("  Saved lm_%s.csv — %d outcomes tested, %d significant (p<0.05), %d (q<0.05)\n",
                pred_name, nrow(res), sum(res$pval < 0.05), sum(res$qval < 0.05)))
}

res_combined <- bind_rows(all_results)
write.csv2(res_combined, "results/1_helius/bp_saltgenes_helius_followup/lm_all_results.csv", row.names = FALSE)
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
        sprintf("results/1_helius/bp_saltgenes_helius_followup/plots_%s_all_outcomes.pdf", pred_name))
    cat(sprintf("Saved: plots_%s_all_outcomes.pdf\n", pred_name))
}

message("\nDone. Results written to results/1_helius/bp_saltgenes_helius_followup/")
