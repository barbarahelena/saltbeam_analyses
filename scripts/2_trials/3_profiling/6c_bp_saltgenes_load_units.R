# Osmoadaptation gene load vs blood pressure, across the three profiling units — SALT-3 + BEAM baseline
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: same as 2c_bp_saltgenes_load_units_helius.R, for the trial cohorts.
# 6_bp_saltgenes_load.R builds gene_load from RPM alone (profile_gene_counts.tsv)
# and regresses delta-BP (high-salt minus low-salt) on it. This script asks
# whether the plain cross-sectional correlation between baseline (low-salt)
# gene load and baseline BP is sensitive to which of the three profiling
# quantifications the load is built from:
#   rpm                raw_count * 1e6 / total_reads
#   raw                raw assigned read count, no normalisation
#   copies_per_genome  raw count scaled to estimated gene copies per cell
#                      (see scripts/genome_size_controls.R)
#
# Design: one row per participant (SALT-3 all diagnosis groups — Healthy/CKD/
# DKD, kept pooled for power — + BEAM Placebo, low-salt / baseline visit
# only) —
#   gene_load     = log10(summed abundance across the gene panel + pseudocount)
# correlated against baseline BP with both Pearson (linear, on the
# log-transformed load) and Spearman (rank-based, robust to outliers/
# non-linearity/the exact log transform) — no covariate adjustment, since the
# question is the bivariate association's sensitivity to the unit (and now
# also to the correlation method), not a confounder-adjusted effect size (see
# 6_bp_saltgenes_load.R for the adjusted delta-BP models).
#
# gene_richness (count of distinct genes detected, >0) is NOT repeated per
# unit: detection is 0/0 under any positive rescaling (raw, rpm and
# copies_per_genome are all zero exactly where the read count is zero), so
# richness and its BP correlation are mathematically identical across units —
# plotting it three times would just repeat the same number. It is computed
# once (from the raw counts) and reported/plotted on its own.
#
# Gene panel: same pooled-detection filter (>=10% of pooled samples) and
# detector gate as 6_bp_saltgenes_load.R, derived once from the gene names and
# reused for all three units so the three builds sum exactly the same
# families.
#
# BP outcomes, baseline / low-salt visit only — SBP, DBP and HR only (MAP
# dropped — it's a deterministic linear combination of SBP/DBP and adds no
# independent information), both measurement types, same set as
# 6_bp_saltgenes_load.R:
#   office       SBP, DBP             (SALT-3: mean of readings 2+3 of 3;
#                                     BEAM: single pre-averaged value per visit)
#   24h ABPM     SBP, DBP, HR         (mean_24h_sys/dia_ABPM / mean_24h_bpm_ABPM
#                                     for SALT-3, Total_systolic/diastolic/HR_Mean
#                                     for BEAM)
#   daytime ABPM SBP, DBP, HR         (mean_day_*_ABPM for SALT-3,
#                                     Awake_*_Mean for BEAM)
#   night ABPM   SBP, DBP, HR         (mean_night_*_ABPM for SALT-3,
#                                     Asleep_*_Mean for BEAM)
# FDR is applied "per row of the heatmap": within each (unit, outcome group)
# combination, across just the outcomes shown in that one panel (e.g.
# SBP+DBP for office; SBP+DBP+HR for a given ABPM period) — not pooled across
# all outcomes. gene_load heatmaps show all three units (one row each per
# panel) so the unit comparison stays visible.
#
# RAAS: baseline renin, aldosterone and aldosterone/renin ratio (ARR), from
# SALT-3's biomarker sheet (ls_renine/ls_aldosterone) and BEAM's
# reninaldo.RDS (visit V2). The two studies used different assays (not the
# same units/scale), so each is log10-transformed and z-scored WITHIN its own
# study before any pooling — an affine transform, so it leaves each study's
# own correlation with gene abundance unchanged while making the pooled
# "all" subset meaningful.
# All of the above is run separately within each subset (all / per-study /
# per-sex, see Section 4).

library(tidyverse)
library(ggthemes)
library(ggsci)

source("scripts/profile_detectors.R")

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

out_dir <- "results/2_trials/combined/bp_saltgenes_load_units"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

units <- c("rpm", "raw", "copies_per_genome")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — SAMPLE / CONDITION METADATA (POOLED ACROSS STUDIES)
# ══════════════════════════════════════════════════════════════════════════════

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

read_gene_profile <- function(path) {
    read_tsv(path, show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "sample_id", values_to = "value") %>%
        pivot_wider(names_from = gene, values_from = value)
}

# Gene panel derived once (same gene names regardless of unit).
genes_salt_rpm <- read_gene_profile(profile_unit_path("SALT", "rpm"))
genes_beam_rpm <- read_gene_profile(profile_unit_path("BEAM", "rpm"))
df_genes_rpm   <- bind_rows(genes_salt_rpm, genes_beam_rpm)
gene_cols_all  <- profile_gene_gate(setdiff(names(df_genes_rpm), "sample_id"),
                                    include_paralog_mixed = TRUE)

sample_meta <- tibble(sample_id = df_genes_rpm$sample_id) %>%
    mutate(
        study = if_else(grepl("^BEAM_", sample_id), "BEAM", "SALT3"),
        participant_id = case_when(
            study == "BEAM"  ~ str_remove(sample_id, "_V[0-9]+$"),
            study == "SALT3" ~ str_remove(sample_id, "_(HSD|LSD)$") %>% str_replace("^S", "SALT3_")
        ),
        condition_raw = case_when(
            study == "BEAM"  ~ str_extract(sample_id, "V[0-9]+$"),
            study == "SALT3" ~ str_extract(sample_id, "(HSD|LSD)$")
        ),
        salt_condition = case_when(
            condition_raw %in% c("LSD", "V2") ~ "low",
            condition_raw %in% c("HSD", "V4") ~ "high"
        )
    ) %>%
    filter(
        !(study == "BEAM" & !participant_id %in% beam_placebo),
        !is.na(salt_condition)
    )

paired_ids <- sample_meta %>%
    group_by(participant_id) %>%
    filter(any(salt_condition == "low") & any(salt_condition == "high")) %>%
    pull(participant_id) %>%
    unique()

baseline_meta <- sample_meta %>%
    filter(participant_id %in% paired_ids, salt_condition == "low")

# ── Sex metadata (pooled across studies, for the sex-stratified analysis) ──────
sex_salt <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit == "LSD", !is.na(sample_id)) %>%
    transmute(participant_id, sex = as.character(sex))

sex_beam <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    transmute(participant_id = ID, sex = as.character(Sex))

sex_meta <- bind_rows(sex_salt, sex_beam) %>% distinct(participant_id, .keep_all = TRUE)

baseline_meta <- baseline_meta %>% left_join(sex_meta, by = "participant_id")

cat(sprintf("Sex known for %d / %d baseline participants (%s)\n",
            sum(!is.na(baseline_meta$sex)), nrow(baseline_meta),
            paste(names(table(baseline_meta$sex)), table(baseline_meta$sex), sep = "=", collapse = ", ")))

# ── Gene prevalence filter — within pooled baseline samples ────────────────────
# Fixed once from RPM (presence/absence is unit-invariant: raw, rpm and
# copies_per_genome are all zero exactly where the read count is zero), then
# reused for raw and copies_per_genome so all three builds sum the same genes.
mat_rpm_baseline <- df_genes_rpm %>%
    filter(sample_id %in% baseline_meta$sample_id) %>%
    select(all_of(c("sample_id", gene_cols_all))) %>%
    column_to_rownames("sample_id")

detect_thr <- 0.10
gene_prev <- vapply(gene_cols_all, function(g)
    sum(mat_rpm_baseline[[g]] > 0, na.rm = TRUE) / nrow(mat_rpm_baseline), numeric(1))
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of pooled baseline samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

# ── Build gene_load for one unit ───────────────────────────────────────────────
build_gene_load <- function(unit) {
    genes_salt <- read_gene_profile(profile_unit_path("SALT", unit))
    genes_beam <- read_gene_profile(profile_unit_path("BEAM", unit))
    mat_full   <- bind_rows(genes_salt, genes_beam) %>% column_to_rownames("sample_id")

    mat <- mat_full[baseline_meta$sample_id, gene_keep]
    mat[is.na(mat)] <- 0

    gene_load_raw <- rowSums(mat)
    log_pseudo    <- min(gene_load_raw[gene_load_raw > 0]) / 2

    tibble(
        participant_id = baseline_meta$participant_id,
        unit           = unit,
        gene_load      = log10(gene_load_raw + log_pseudo)
    )
}

df_units <- bind_rows(lapply(units, build_gene_load)) %>%
    mutate(unit = factor(unit, levels = units))

cat(sprintf("Baseline gene load built for %d unit(s), %d genes, %s participants each\n",
            length(units), length(gene_keep), paste(table(df_units$unit), collapse = "/")))

# ── Build gene_richness once (unit-invariant — see header) ─────────────────────
build_gene_richness <- function() {
    genes_salt <- read_gene_profile(profile_unit_path("SALT", "raw"))
    genes_beam <- read_gene_profile(profile_unit_path("BEAM", "raw"))
    mat_full   <- bind_rows(genes_salt, genes_beam) %>% column_to_rownames("sample_id")

    mat <- mat_full[baseline_meta$sample_id, gene_keep]
    mat[is.na(mat)] <- 0

    tibble(
        participant_id = baseline_meta$participant_id,
        gene_richness  = rowSums(mat > 0)
    )
}

df_richness <- build_gene_richness()

cat(sprintf("Baseline gene richness built once (unit-invariant), %d participants\n",
            nrow(df_richness)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — BASELINE (LOW-SALT) BP — OFFICE + 24H ABPM
# ══════════════════════════════════════════════════════════════════════════════
# Office BP: SALT-3 records 3 raw readings per visit (sys_bp_1/2/3,
# dia_bp_1/2/3); the last 2 are averaged here (more consistent than reading 1,
# which tends to be higher / less settled) rather than using the pre-computed
# mean_sys_bp/mean_dia_bp (averaged over all 3). BEAM's officebp_summary.RDS
# is already a single averaged value per visit (non-integer Systolic/
# Diastolic values confirm this — no per-reading columns are available), so it
# is used as-is.

bp_salt_baseline <- readRDS("data/processed_data/SALT3_long_bp.rds") %>%
    filter(visit == "LSD") %>%
    transmute(participant_id,
             SBP = (sys_bp_2 + sys_bp_3) / 2,
             DBP = (dia_bp_2 + dia_bp_3) / 2,
             abpm_sys = mean_24h_sys_ABPM, abpm_dia = mean_24h_dia_ABPM,
             abpm_hr  = mean_24h_bpm_ABPM,
             day_sys  = mean_day_sys_ABPM, day_dia = mean_day_dia_ABPM,
             day_hr   = mean_day_bpm_ABPM,
             night_sys = mean_night_sys_ABPM, night_dia = mean_night_dia_ABPM,
             night_hr  = mean_night_bpm_ABPM)

bp_beam_baseline <- readRDS("data/BEAM/officebp_summary.RDS") %>%
    filter(visit == "V2") %>%
    rename(participant_id = ID) %>%
    transmute(participant_id, SBP = Systolic, DBP = Diastolic)

abpm_beam_baseline <- readRDS("data/BEAM/abpm_total.RDS") %>%
    filter(visit == "V2") %>%
    rename(participant_id = ID) %>%
    transmute(participant_id, abpm_sys = Total_systolic_Mean, abpm_dia = Total_diastolic_Mean,
             abpm_hr = Total_HR_Mean,
             day_sys  = Awake_systolic_Mean, day_dia = Awake_diastolic_Mean,
             day_hr = Awake_HR_Mean,
             night_sys = Asleep_systolic_Mean, night_dia = Asleep_diastolic_Mean,
             night_hr = Asleep_HR_Mean)

bp_beam_baseline <- bp_beam_baseline %>% left_join(abpm_beam_baseline, by = "participant_id")

bp_baseline <- bind_rows(bp_salt_baseline, bp_beam_baseline)

# ── RAAS: baseline renin, aldosterone, aldosterone/renin ratio (ARR) ───────────
# SALT-3 and BEAM used different assays (SALT-3 ls_renine spans ~1-1584,
# BEAM Renin spans ~3-19 — not the same units), so the raw values cannot be
# pooled directly. log10-transformed, then z-scored WITHIN each study before
# combining: this is an affine transform per study, so it leaves the
# per-study Pearson/Spearman correlation with gene abundance completely
# unchanged, while making the pooled "all" subset's correlation meaningful
# (same device as a one-stage meta-analytic model with a study offset/scale).
raas_salt_baseline <- readxl::read_excel("data/SALT/dataset biomarkers compleet -LOD door 2 (MK).xlsx") %>%
    transmute(participant_id = paste0("SALT3_", str_pad(`Participant Id`, 3, pad = "0")),
             renin = ls_renine, aldosterone = ls_aldosterone)

raas_beam_baseline <- readRDS("data/BEAM/reninaldo.RDS") %>%
    filter(visit == "V2") %>%
    transmute(participant_id = ID, renin = Renin, aldosterone = Aldosterone)

raas_baseline <- bind_rows(raas_salt_baseline, raas_beam_baseline) %>%
    left_join(baseline_meta %>% select(participant_id, study), by = "participant_id") %>%
    mutate(arr = aldosterone / renin) %>%
    group_by(study) %>%
    mutate(across(c(renin, aldosterone, arr), ~ as.numeric(scale(log10(.x))),
                  .names = "{.col}_z")) %>%
    ungroup() %>%
    select(participant_id, renin_z, aldosterone_z, arr_z)

cat(sprintf("RAAS (renin/aldosterone) matched to baseline participants: %d / %d (SALT3 %d, BEAM %d)\n",
            sum(baseline_meta$participant_id %in% raas_baseline$participant_id), nrow(baseline_meta),
            sum(raas_salt_baseline$participant_id %in% baseline_meta$participant_id),
            sum(raas_beam_baseline$participant_id %in% baseline_meta$participant_id)))

bp_baseline <- bp_baseline %>% left_join(raas_baseline, by = "participant_id")

df_load     <- df_units %>% inner_join(bp_baseline, by = "participant_id") %>%
    left_join(baseline_meta %>% select(participant_id, study, sex), by = "participant_id")
df_richness_bp <- df_richness %>% inner_join(bp_baseline, by = "participant_id") %>%
    left_join(baseline_meta %>% select(participant_id, study, sex), by = "participant_id")

cat(sprintf("Combined — %d rows with both gene load and baseline BP (%d participants x %d units)\n",
            nrow(df_load), length(unique(df_load$participant_id)), length(units)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — CORRELATIONS WITH BASELINE BP
# ══════════════════════════════════════════════════════════════════════════════

bp_outcomes <- list(
    SBP       = "Office SBP (mmHg)",
    DBP       = "Office DBP (mmHg)",
    abpm_sys  = "24h ABPM SBP (mmHg)",
    abpm_dia  = "24h ABPM DBP (mmHg)",
    abpm_hr   = "24h ABPM HR (bpm)",
    day_sys   = "Daytime ABPM SBP (mmHg)",
    day_dia   = "Daytime ABPM DBP (mmHg)",
    day_hr    = "Daytime ABPM HR (bpm)",
    night_sys = "Night-time ABPM SBP (mmHg)",
    night_dia = "Night-time ABPM DBP (mmHg)",
    night_hr  = "Night-time ABPM HR (bpm)",
    renin_z       = "Renin (log10, z-scored within study)",
    aldosterone_z = "Aldosterone (log10, z-scored within study)",
    arr_z         = "Aldosterone/renin ratio (log10, z-scored within study)"
)

cor_one <- function(d, pred, outcome, method = "pearson") {
    d$x <- d[[pred]]
    d$y <- d[[outcome]]
    d   <- d %>% filter(!is.na(x), !is.na(y))
    if (nrow(d) < 10) return(NULL)

    ct <- suppressWarnings(cor.test(d$x, d$y, method = method))
    tibble(predictor = pred, outcome = outcome, n = nrow(d),
           r = round(unname(ct$estimate), 4),
           ci_low = if (method == "pearson") round(ct$conf.int[1], 4) else NA_real_,
           ci_high = if (method == "pearson") round(ct$conf.int[2], 4) else NA_real_,
           pval = round(ct$p.value, 5))
}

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

office_outcomes <- c("SBP", "DBP")
abpm_24h_outcomes   <- c("abpm_sys", "abpm_dia", "abpm_hr")
abpm_day_outcomes   <- c("day_sys", "day_dia", "day_hr")
abpm_night_outcomes <- c("night_sys", "night_dia", "night_hr")
raas_outcomes       <- c("renin_z", "aldosterone_z", "arr_z")

outcome_groups <- list(
    office = list(outcomes = office_outcomes,     title = "office BP",       file = "office",    width = 5),
    abpm   = list(outcomes = abpm_24h_outcomes,   title = "24h ABPM",        file = "abpm_24h",  width = 6),
    day    = list(outcomes = abpm_day_outcomes,   title = "daytime ABPM",    file = "abpm_day",  width = 6),
    night  = list(outcomes = abpm_night_outcomes, title = "night-time ABPM", file = "abpm_night", width = 6),
    raas   = list(outcomes = raas_outcomes,       title = "RAAS (renin/aldosterone)", file = "raas", width = 6)
)

# FDR is applied "per row of the heatmap" — i.e. within each (unit, outcome
# group) combination, across the outcomes shown in that one heatmap panel
# (e.g. SBP/DBP for office, or sys/dia/HR for one ABPM period). This keeps the
# multiple-testing family matched to what's visually compared in a single
# heatmap, rather than pooling all 11 outcomes together.
fdr_per_group <- function(res) {
    res %>%
        mutate(outcome_group = case_when(
            outcome %in% office_outcomes     ~ "office",
            outcome %in% abpm_24h_outcomes    ~ "abpm_24h",
            outcome %in% abpm_day_outcomes    ~ "abpm_day",
            outcome %in% abpm_night_outcomes  ~ "abpm_night",
            outcome %in% raas_outcomes        ~ "raas"
        )) %>%
        group_by(unit, outcome_group) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        select(-outcome_group)
}

make_load_heatmap <- function(res, outcomes, title_suffix, file_suffix, width, sub_dir, method_lab) {
    p <- res %>%
        filter(outcome %in% outcomes) %>%
        mutate(stars = sig_stars(qval),
               outcome_lab = recode(outcome, !!!bp_outcomes),
               outcome_lab = factor(outcome_lab, levels = unlist(bp_outcomes[outcomes])),
               unit = factor(unit, levels = units)) %>%
        ggplot(aes(x = outcome_lab, y = unit, fill = r)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.2f%s", r, stars)), size = 3.6) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                             midpoint = 0, limits = c(-1, 1), name = sprintf("%s r", method_lab)) +
        labs(title = sprintf("Osmoadaptation gene load vs %s, by profiling unit", title_suffix),
             subtitle = sprintf("%s correlation — * q<0.05  ** q<0.01  *** q<0.001 (FDR within unit x outcome group)", method_lab),
             x = NULL, y = "Profiling unit") +
        theme_Publication(base_size = 13) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1, size = rel(1)),
              axis.text.y = element_text(size = rel(1)),
              plot.subtitle = element_text(size = rel(0.75)))

    ggsave(file.path(sub_dir, sprintf("heatmap_gene_load_%s.pdf", file_suffix)), p,
           width = width, height = 4, device = cairo_pdf)
}

make_richness_heatmap <- function(res, sub_dir, method_lab) {
    p <- res %>%
        mutate(stars = sig_stars(qval),
               outcome_lab = recode(outcome, !!!bp_outcomes),
               outcome_lab = factor(outcome_lab, levels = unlist(bp_outcomes[names(bp_outcomes)])),
               measure = case_when(
                   outcome %in% office_outcomes     ~ "Office",
                   outcome %in% abpm_24h_outcomes    ~ "24h ABPM",
                   outcome %in% abpm_day_outcomes    ~ "Daytime ABPM",
                   outcome %in% abpm_night_outcomes  ~ "Night-time ABPM",
                   outcome %in% raas_outcomes        ~ "RAAS"
               ),
               measure = factor(measure, levels = c("Office", "24h ABPM", "Daytime ABPM", "Night-time ABPM", "RAAS"))) %>%
        ggplot(aes(x = outcome_lab, y = "gene_richness", fill = r)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.2f%s", r, stars)), size = 3.6) +
        facet_grid(~measure, scales = "free_x", space = "free_x") +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                             midpoint = 0, limits = c(-1, 1), name = sprintf("%s r", method_lab)) +
        labs(title = "Osmoadaptation gene richness vs BP and RAAS",
             subtitle = sprintf("%s correlation — * q<0.05  ** q<0.01  *** q<0.001 (FDR within each panel; unit-invariant)", method_lab),
             x = NULL, y = NULL) +
        theme_Publication(base_size = 13) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1, size = rel(1)),
              axis.text.y = element_blank(),
              plot.subtitle = element_text(size = rel(0.75)))

    ggsave(file.path(sub_dir, "heatmap_gene_richness.pdf"), p,
           width = 13, height = 3, device = cairo_pdf)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — RUN FOR EACH SUBSET x METHOD: ALL / PER STUDY / PER SEX, PEARSON / SPEARMAN
# ══════════════════════════════════════════════════════════════════════════════
# Gene load heatmaps show all three units (one row each) so the unit
# comparison is still visible — only the FDR correction was changed (now
# computed within each unit x outcome-group "row/panel" shown, not pooled
# across all 11 outcomes). Both Pearson (linear) and Spearman (rank, robust
# to outliers/non-linearity) are run on every subset so the two can be
# compared directly — Spearman drops the CI columns (cor.test doesn't return
# them for this method) but is otherwise computed/plotted identically.

run_subset <- function(filter_expr, subset_name, method = "pearson") {
    method_lab <- tools::toTitleCase(method)
    sub_dir <- file.path(out_dir, method, subset_name)
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)

    dl <- df_load %>% filter(!!filter_expr)
    dr <- df_richness_bp %>% filter(!!filter_expr)

    n_part <- length(unique(dl$participant_id))
    cat(sprintf("\n--- [%s] Subset '%s': %d participants ---\n", method_lab, subset_name, n_part))
    if (n_part < 10) {
        cat("  Too few participants — skipping\n")
        return(invisible(NULL))
    }

    res_load <- expand_grid(unit = units, outcome = names(bp_outcomes)) %>%
        pmap_dfr(function(unit, outcome) {
            d <- dl %>% filter(unit == !!unit)
            r <- cor_one(d, "gene_load", outcome, method = method)
            if (is.null(r)) return(NULL)
            r %>% mutate(unit = unit, .before = 1)
        }) %>%
        fdr_per_group() %>%
        arrange(outcome, unit)

    res_richness <- names(bp_outcomes) %>%
        map_dfr(~ cor_one(dr, "gene_richness", .x, method = method)) %>%
        mutate(unit = "raw") %>%
        fdr_per_group() %>%
        select(-unit) %>%
        arrange(outcome)

    write.csv2(res_load, file.path(sub_dir, "correlations_gene_load_by_unit.csv"), row.names = FALSE)
    write.csv2(res_richness, file.path(sub_dir, "correlations_gene_richness.csv"), row.names = FALSE)
    cat(sprintf("  Saved correlations CSVs (%d gene_load rows, %d gene_richness rows)\n",
                nrow(res_load), nrow(res_richness)))

    for (g in outcome_groups) {
        if (nrow(res_load %>% filter(outcome %in% g$outcomes)) > 0) {
            make_load_heatmap(res_load, g$outcomes, g$title, g$file, g$width, sub_dir, method_lab)
        }
    }
    make_richness_heatmap(res_richness, sub_dir, method_lab)
    cat(sprintf("  Saved plots to %s/\n", sub_dir))

    res_load %>% mutate(method = method, subset = subset_name, .before = 1)
}

subsets <- list(
    all   = quote(TRUE),
    SALT3 = quote(study == "SALT3"),
    BEAM  = quote(study == "BEAM"),
    Male  = quote(sex == "Male"),
    Female = quote(sex == "Female")
)

methods <- c("pearson", "spearman")

res_all_subsets <- expand_grid(method = methods, subset_name = names(subsets)) %>%
    pmap_dfr(function(method, subset_name) {
        run_subset(subsets[[subset_name]], subset_name, method = method)
    })

write.csv2(res_all_subsets, file.path(out_dir, "correlations_gene_load_all_subsets.csv"), row.names = FALSE)
cat(sprintf("\nSaved correlations_gene_load_all_subsets.csv — %d rows\n", nrow(res_all_subsets)))

message(sprintf("\nDone. Results written to %s/", out_dir))
