# Osmoadaptation gene load vs blood pressure, across the profiling units — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: 2a/2b_bp_saltgenes_load_helius_*.R build gene_load from RPM alone.
# RPM is copies per cell divided by reads per cell, so it is diluted by both a
# bigger community genome size and sequencing depth — neither of which is the
# biology the panel is meant to capture. This script asks whether the BP
# correlation survives when the same sum is built from another
# quantifications of the same profile calls:
#   rpm                raw_count * 1e6 / reads processed  (the existing metric)
#   raw                raw assigned read count, no normalisation at all
#   (copies_per_genome was a third unit; the refdb v11 profile run ships no
#   marker set, so that arm is gone until a run with markers.)
#
# Under v11 the run processed at most 10M reads per sample, so raw = 10 x RPM
# in every sample at or above the cap: all 44 SALT samples, 946/952 HELIUS,
# 46/63 BEAM. The raw arm therefore differs from RPM only through the
# shallower samples, and a raw/RPM agreement is weak evidence on its own.
# A correlation that only shows up in one unit is a normalisation artefact,
# not a biological one.
#
# Design: one row per participant, parallel builds of
#   gene_load     = log10(summed abundance across the gene panel + pseudocount)
# correlated (Pearson) against BP — no covariate adjustment, unlike the lm()
# models in 2a/2b, since the question here is the bivariate association's
# sensitivity to the unit, not a confounder-adjusted effect size.
#
# gene_richness (count of distinct genes detected, >0) is NOT repeated per
# unit: detection is 0/0 under any positive rescaling (raw and rpm
# are both zero exactly where the read count is zero), so
# richness and its BP correlation are mathematically identical across units —
# plotting it per unit would just repeat the same number. It is computed
# once (from the raw counts) and reported/plotted on its own.
#
# Run over all 3 x 2 = 6 combinations of:
#   cohort     all / nodm / nodrugs (SALTBEAM_HELIUS_COHORT, see
#              scripts/helius_cohort.R) — nodm and nodrugs restrict the
#              outcome set to the BP panel (SBP, DBP, MAP, HT_BPMed), so each
#              cohort writes its own set of outcomes tested
#   timepoint  baseline / follow-up
# each to its own results subdirectory, so none overwrite each other.
#
# Gene panel: same detector gate as 2a/2b (profile_gene_gate, omnipresence-
# only, paralog_mixed kept in), derived once from the gene names and reused
# for every unit so the builds sum exactly the same families. The
# gate itself does not depend on cohort or timepoint.
#
# Outcomes: SBP, DBP, MAP (continuous, antihypertensive users excluded);
# HT_BPMed (binary, point-biserial) — restricted to the BP panel automatically
# in nodm/nodrugs via cohort_keep_outcomes(). FDR applied once per predictor
# (gene_load: within predictor x unit; gene_richness: across the outcomes
# alone), within each cohort x timepoint run, across whichever outcomes survive.

library(tidyverse)
library(ggthemes)
library(ggsci)

source("scripts/profile_detectors.R")

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

units <- c("rpm", "raw")

# Gene panel derived once from the gene names in the matrix (identical gene
# set across units, cohorts and timepoints — only the values and the sample
# set differ).
gene_names    <- read_profile_counts("HELIUS", long = FALSE, unit = "rpm") %>%
    names() %>% setdiff("sampleID")
gene_cols_all <- profile_gene_gate(gene_names, include_paralog_mixed = TRUE)

min_genes_detected <- 10

theme_Publication <- function(base_size = 12, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.9), hjust = 0.5),
            text             = element_text(),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background  = element_rect(colour = NA, fill = NA),
            axis.text        = element_text(),
            axis.ticks       = element_blank(),
            legend.position  = "right",
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

sig_stars <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")

# ── Build gene_load for one unit, given this run's clinical table ─────────────
# Returns gene_load only; gene_richness is unit-invariant and is built
# separately by build_gene_richness().
build_gene_load <- function(unit, clin) {
    genes_wide <- read_profile_counts("HELIUS", long = FALSE, unit = unit) %>%
        select(all_of(c("sampleID", gene_cols_all)))

    df <- clin %>% inner_join(genes_wide, by = "sampleID")

    gene_mat_raw <- as.matrix(df[gene_cols_all])
    gene_mat_raw[is.na(gene_mat_raw)] <- 0
    sample_richness_all <- rowSums(gene_mat_raw > 0)
    n_dropped <- sum(sample_richness_all < min_genes_detected)
    if (n_dropped > 0) {
        cat(sprintf("[%s] Dropping %d sample(s) with <%d/%d genes detected\n",
                    unit, n_dropped, min_genes_detected, length(gene_cols_all)))
        df <- df[sample_richness_all >= min_genes_detected, ]
    }

    gene_mat <- as.matrix(df[gene_cols_all])
    gene_mat[is.na(gene_mat)] <- 0
    gene_load_raw <- rowSums(gene_mat)
    log_pseudo    <- min(gene_load_raw[gene_load_raw > 0]) / 2

    df %>%
        transmute(
            sampleID,
            unit      = unit,
            gene_load = log10(gene_load_raw + log_pseudo),
            SBP, DBP, MAP, HT_BPMed, AntiHT
        )
}

# ── Build gene_richness once (unit-invariant: raw/rpm share
# the same zero pattern, so detection — and therefore richness — does not
# depend on which one is used). Built from raw counts, arbitrarily. ──────────
build_gene_richness <- function(clin) {
    genes_wide <- read_profile_counts("HELIUS", long = FALSE, unit = "raw") %>%
        select(all_of(c("sampleID", gene_cols_all)))

    df <- clin %>% inner_join(genes_wide, by = "sampleID")

    gene_mat <- as.matrix(df[gene_cols_all])
    gene_mat[is.na(gene_mat)] <- 0
    sample_richness_all <- rowSums(gene_mat > 0)
    n_dropped <- sum(sample_richness_all < min_genes_detected)
    if (n_dropped > 0) {
        df <- df[sample_richness_all >= min_genes_detected, ]
        gene_mat <- gene_mat[sample_richness_all >= min_genes_detected, , drop = FALSE]
    }

    df %>%
        transmute(
            sampleID,
            gene_richness = rowSums(gene_mat > 0),
            SBP, DBP, MAP, HT_BPMed, AntiHT
        )
}

# Pearson (point-biserial for the binary outcome, same statistic).
cor_one <- function(d, pred, outcome, binary) {
    d$x <- d[[pred]]
    d$y <- if (binary) as.numeric(d[[outcome]] == "Yes") else d[[outcome]]
    if (!binary) d <- d %>% filter(AntiHT == "No")
    d <- d %>% filter(!is.na(x), !is.na(y))
    if (nrow(d) < 20 || sd(d$y) == 0) return(NULL)

    ct <- cor.test(d$x, d$y, method = "pearson")
    tibble(predictor = pred, outcome = outcome, n = nrow(d),
           r = round(unname(ct$estimate), 4),
           ci_low = round(ct$conf.int[1], 4), ci_high = round(ct$conf.int[2], 4),
           pval = round(ct$p.value, 5))
}

predictors <- list(
    gene_load     = "log10 total osmoadaptation gene abundance",
    gene_richness = "Osmoadaptation gene richness, count"
)

# ── One full run: one cohort x one timepoint ───────────────────────────────────
run_one <- function(cohort, tp) {
    Sys.setenv(SALTBEAM_HELIUS_COHORT = cohort)
    .cohort_state$announced <- NULL   # re-print the banner for this cohort

    tp_slug <- if (tp == "baseline") "baseline" else "followup"
    out_dir <- cohort_out(sprintf("results/1_helius/2_profiling/bp_saltgenes_load_units_helius/%s",
                                  tp_slug))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    cat(sprintf("\n═══ cohort=%s, timepoint=%s ═══\n", cohort, tp))

    clin <- helius_clinical() %>%
        filter(timepoint == tp) %>%
        mutate(MAP = (SBP + 2 * DBP) / 3)

    bp_outcomes <- cohort_keep_outcomes(list(
        SBP      = "Systolic BP (mmHg)",
        DBP      = "Diastolic BP (mmHg)",
        MAP      = "Mean arterial pressure (mmHg)",
        HT_BPMed = "Hypertension"
    ))
    is_binary <- c(SBP = FALSE, DBP = FALSE, MAP = FALSE, HT_BPMed = TRUE)[names(bp_outcomes)]

    # ── gene_load: per unit, correlated separately, FDR within unit ────────
    df_units <- bind_rows(lapply(units, build_gene_load, clin = clin)) %>%
        mutate(unit = factor(unit, levels = units))

    cat(sprintf("gene_load built for %d unit(s), %d genes, %s samples each\n",
                length(units), length(gene_cols_all),
                paste(table(df_units$unit), collapse = "/")))

    res_load <- expand_grid(unit = units, outcome = names(bp_outcomes)) %>%
        pmap_dfr(function(unit, outcome) {
            d <- df_units %>% filter(unit == !!unit)
            r <- cor_one(d, "gene_load", outcome, is_binary[[outcome]])
            if (is.null(r)) return(NULL)
            r %>% mutate(unit = unit, .before = 1)
        }) %>%
        group_by(unit) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        arrange(outcome, unit)

    write.csv2(res_load, file.path(out_dir, "correlations_gene_load_by_unit.csv"), row.names = FALSE)
    cat(sprintf("Saved correlations_gene_load_by_unit.csv — %d rows\n", nrow(res_load)))
    print(res_load, n = Inf)

    # ── gene_richness: unit-invariant, computed and reported once ─────────────
    df_rich <- build_gene_richness(clin)

    res_rich <- bind_rows(lapply(names(bp_outcomes), function(outcome)
        cor_one(df_rich, "gene_richness", outcome, is_binary[[outcome]])
    ))
    if (nrow(res_rich) > 0) {
        res_rich <- res_rich %>%
            mutate(qval = p.adjust(pval, method = "fdr")) %>%
            arrange(outcome)
    }

    write.csv2(res_rich, file.path(out_dir, "correlations_gene_richness.csv"), row.names = FALSE)
    cat(sprintf("Saved correlations_gene_richness.csv — %d rows\n", nrow(res_rich)))
    print(res_rich, n = Inf)

    res <- bind_rows(
        res_load %>% mutate(predictor = "gene_load", .before = 1),
        res_rich %>% mutate(predictor = "gene_richness", unit = NA_character_, .before = 1)
    )

    if (nrow(res_load) == 0) {
        cat("No gene_load models fitted — skipping gene_load heatmap\n")
    } else {
        p_heat_load <- res_load %>%
            mutate(stars = sig_stars(qval)) %>%
            ggplot(aes(x = outcome, y = unit, fill = r)) +
            geom_tile(colour = "white") +
            geom_text(aes(label = sprintf("%.2f%s", r, stars)), size = 3.2) +
            scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                 midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
            labs(title = sprintf("Osmoadaptation gene load vs BP, by profiling unit — HELIUS %s (%s)",
                                 tp, cohort_tag(cohort)),
                 subtitle = sprintf("* q<0.05  ** q<0.01  *** q<0.001 (FDR within unit, %d BP outcome(s))",
                                   length(bp_outcomes)),
                 x = NULL, y = "Profiling unit") +
            theme_Publication()

        ggsave(file.path(out_dir, "heatmap_gene_load_by_unit.pdf"), p_heat_load,
               width = 6, height = 3, device = cairo_pdf)
        cat("Saved heatmap_gene_load_by_unit.pdf\n")
    }

    if (nrow(res_rich) == 0) {
        cat("No gene_richness models fitted — skipping gene_richness plot\n")
    } else {
        p_bar_rich <- res_rich %>%
            mutate(stars = sig_stars(qval)) %>%
            ggplot(aes(x = outcome, y = r, fill = r)) +
            geom_col(width = 0.6) +
            geom_hline(yintercept = 0, colour = "grey40") +
            geom_text(aes(label = sprintf("%.2f%s", r, stars),
                         vjust = if_else(r >= 0, -0.4, 1.2)), size = 3.4) +
            scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                 midpoint = 0, limits = c(-1, 1), guide = "none") +
            labs(title = sprintf("Osmoadaptation gene richness vs BP — HELIUS %s (%s)",
                                 tp, cohort_tag(cohort)),
                 subtitle = sprintf("* q<0.05  ** q<0.01  *** q<0.001 (FDR across %d BP outcome(s)) — unit-invariant",
                                   length(bp_outcomes)),
                 x = NULL, y = "Pearson r") +
            theme_Publication()

        ggsave(file.path(out_dir, "barplot_gene_richness.pdf"), p_bar_rich,
               width = 5, height = 4, device = cairo_pdf)
        cat("Saved barplot_gene_richness.pdf\n")
    }

    invisible(res)
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN — all 3 cohorts x 2 timepoints
# ══════════════════════════════════════════════════════════════════════════════

cohorts    <- c("all", "nodm", "nodrugs")
timepoints <- c("baseline", "follow-up")

all_res <- expand_grid(cohort = cohorts, tp = timepoints) %>%
    pmap(function(cohort, tp) run_one(cohort, tp) %>% mutate(cohort = cohort, timepoint = tp))

res_combined <- bind_rows(all_res)
write.csv2(res_combined,
           "results/1_helius/2_profiling/bp_saltgenes_load_units_helius/correlations_all_cohorts_timepoints.csv",
           row.names = FALSE)

# Restore the default cohort so this script doesn't leave SALTBEAM_HELIUS_COHORT
# set for anything sourced afterwards in the same R session.
Sys.unsetenv("SALTBEAM_HELIUS_COHORT")
.cohort_state$announced <- NULL

message(sprintf("\nDone. %d rows across %d cohort(s) x %d timepoint(s). Results written under results/1_helius/2_profiling/bp_saltgenes_load_units_helius/",
                nrow(res_combined), length(cohorts), length(timepoints)))

