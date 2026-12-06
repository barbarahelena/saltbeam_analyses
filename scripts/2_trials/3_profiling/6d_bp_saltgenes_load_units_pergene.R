# Osmoadaptation genes (individually) vs blood pressure, across the three profiling units — SALT-3 + BEAM baseline
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: same as 6c_bp_saltgenes_load_units.R, but per gene instead of the
# summed gene_load — for each of the 29 panel genes, is its baseline
# (low-salt) abundance correlated with baseline BP, and is that correlation
# sensitive to which of the three profiling quantifications is used?
#   rpm                raw_count * 1e6 / total_reads
#   raw                raw assigned read count, no normalisation
#   copies_per_genome  raw count scaled to estimated gene copies per cell
#                      (see scripts/genome_size_controls.R)
#
# Design: one row per participant x gene x unit —
#   gene_abundance = log10(value + pseudocount), pseudocount = half the
#                    smallest nonzero value for that gene x unit
# correlated against baseline BP (office SBP/DBP; 24h/daytime/night-time ABPM
# SBP/DBP/HR — MAP dropped, it's a deterministic combination of SBP/DBP and
# adds no independent information) and against baseline RAAS (renin,
# aldosterone, aldosterone/renin ratio — see 6c for the cross-study z-scoring
# this requires) with both Pearson (linear) and Spearman (rank-based) — no
# covariate adjustment, same rationale as 6c.
#
# Gene panel and sample/BP definitions are identical to 6c
# (gene_keep, baseline_meta, bp_baseline) so the two scripts are directly
# comparable gene-by-gene and unit-by-unit.
#
# FDR is applied within each (unit, outcome) combination, across the panel
# genes — i.e. the multiple-testing family is "which of the ~25 genes show a
# BP association", separately for each unit/outcome pair (this is already the
# finest sensible grouping: each heatmap row is one gene, so correcting per
# outcome column, as done here, never pools across more outcomes than are
# shown in one heatmap panel).
#
# All of the above is run separately within each subset (all / per-study /
# per-sex) — see Section 4.

library(tidyverse)
library(ggthemes)
library(ggsci)

source("scripts/profile_detectors.R")

out_dir <- "results/2_trials/combined/bp_saltgenes_load_units_pergene"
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
# Fixed once from RPM (presence/absence is unit-invariant), reused for raw and
# copies_per_genome so all three units test exactly the same gene set.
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

# ── Build per-gene abundance (long: participant x gene x unit) ────────────────
build_gene_abundance <- function(unit) {
    genes_salt <- read_gene_profile(profile_unit_path("SALT", unit))
    genes_beam <- read_gene_profile(profile_unit_path("BEAM", unit))
    mat_full   <- bind_rows(genes_salt, genes_beam) %>% column_to_rownames("sample_id")

    mat <- mat_full[baseline_meta$sample_id, gene_keep]
    mat[is.na(mat)] <- 0

    mat %>%
        as_tibble(rownames = "sample_id") %>%
        left_join(baseline_meta %>% select(sample_id, participant_id), by = "sample_id") %>%
        select(-sample_id) %>%
        pivot_longer(-participant_id, names_to = "gene", values_to = "value") %>%
        group_by(gene) %>%
        mutate(log_pseudo = if (any(value > 0)) min(value[value > 0]) / 2 else 1e-6,
               gene_abundance = log10(value + log_pseudo)) %>%
        ungroup() %>%
        mutate(unit = unit) %>%
        select(participant_id, gene, unit, gene_abundance)
}

df_genes_units <- bind_rows(lapply(units, build_gene_abundance)) %>%
    mutate(unit = factor(unit, levels = units))

cat(sprintf("Baseline per-gene abundance built for %d unit(s) x %d genes, %s participants each\n",
            length(units), length(gene_keep), paste(table(df_genes_units$unit) / length(gene_keep), collapse = "/")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — BASELINE (LOW-SALT) BP — OFFICE + 24H/DAY/NIGHT ABPM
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
# Same device as 6c: SALT-3 and BEAM used different assays (not the same
# units/scale), so each is log10-transformed and z-scored WITHIN its own
# study before pooling — an affine transform per study, so it leaves each
# study's own correlation with gene abundance unchanged.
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

df_all <- df_genes_units %>% inner_join(bp_baseline, by = "participant_id") %>%
    left_join(baseline_meta %>% select(participant_id, study, sex), by = "participant_id")

cat(sprintf("Combined — %d rows (participant x gene x unit) with baseline BP (%d participants)\n",
            nrow(df_all), length(unique(df_all$participant_id))))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — CORRELATIONS WITH BASELINE BP, PER GENE x UNIT x OUTCOME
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

office_outcomes    <- c("SBP", "DBP")
abpm_24h_outcomes  <- c("abpm_sys", "abpm_dia", "abpm_hr")
abpm_day_outcomes  <- c("day_sys", "day_dia", "day_hr")
abpm_night_outcomes <- c("night_sys", "night_dia", "night_hr")
raas_outcomes       <- c("renin_z", "aldosterone_z", "arr_z")

outcome_groups <- list(
    office = list(outcomes = office_outcomes,     title = "office BP",       file = "office"),
    abpm   = list(outcomes = abpm_24h_outcomes,   title = "24h ABPM",        file = "abpm_24h"),
    day    = list(outcomes = abpm_day_outcomes,   title = "daytime ABPM",    file = "abpm_day"),
    night  = list(outcomes = abpm_night_outcomes, title = "night-time ABPM", file = "abpm_night"),
    raas   = list(outcomes = raas_outcomes,       title = "RAAS (renin/aldosterone)", file = "raas")
)

cor_one <- function(d, outcome, method = "pearson") {
    d$y <- d[[outcome]]
    d   <- d %>% filter(!is.na(gene_abundance), !is.na(y))
    if (nrow(d) < 10) return(NULL)

    ct <- suppressWarnings(cor.test(d$gene_abundance, d$y, method = method))
    tibble(n = nrow(d),
           r = round(unname(ct$estimate), 4),
           ci_low = if (method == "pearson") round(ct$conf.int[1], 4) else NA_real_,
           ci_high = if (method == "pearson") round(ct$conf.int[2], 4) else NA_real_,
           pval = round(ct$p.value, 5))
}

# FDR is applied within each (unit, outcome) combination, across the genes —
# i.e. the multiple-testing family is "which genes" for one heatmap column
# (one outcome, one unit). This was already the correct scope here (unlike
# 6c's gene_load heatmaps, each column/outcome in a per-gene heatmap already
# corresponds to exactly one outcome, so no further grouping is needed).
fdr_per_group <- function(res) {
    res %>%
        group_by(unit, outcome) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup()
}

theme_Publication <- function(base_size = 13, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.9), hjust = 0.5),
            plot.subtitle    = element_text(size = rel(0.75)),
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

make_pergene_heatmap <- function(res, outcomes, title_suffix, file_suffix, gene_order, unit, sub_dir, method_lab) {
    p <- res %>%
        filter(outcome %in% outcomes, unit == !!unit) %>%
        mutate(stars = sig_stars(qval),
               outcome_lab = recode(outcome, !!!bp_outcomes),
               outcome_lab = factor(outcome_lab, levels = unlist(bp_outcomes[outcomes])),
               gene = factor(gene, levels = rev(gene_order))) %>%
        ggplot(aes(x = outcome_lab, y = gene, fill = r)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.2f%s", r, stars)), size = 2.8) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                             midpoint = 0, limits = c(-1, 1), name = sprintf("%s r", method_lab)) +
        labs(title = sprintf("Osmoadaptation genes vs %s (unit: %s)", title_suffix, unit),
             subtitle = sprintf("%s correlation — * q<0.05  ** q<0.01  *** q<0.001 (FDR within unit x outcome, across genes)", method_lab),
             x = NULL, y = NULL) +
        theme_Publication() +
        theme(axis.text.x = element_text(angle = 30, hjust = 1, size = rel(1)),
              axis.text.y = element_text(size = rel(0.85)))

    ggsave(file.path(sub_dir, sprintf("heatmap_pergene_%s_%s.pdf", file_suffix, unit)), p,
           width = 5 + 0.6 * length(outcomes), height = 0.22 * length(gene_order) + 2.5,
           device = cairo_pdf, limitsize = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — RUN FOR EACH SUBSET x METHOD: ALL / PER STUDY / PER SEX, PEARSON / SPEARMAN
# ══════════════════════════════════════════════════════════════════════════════
# Mirrors 6c: both Pearson and Spearman are run, and the whole per-gene
# analysis is repeated within each subset (all / per study / per sex). One
# heatmap is written per (subset, method, outcome group, unit) — i.e. the
# unit comparison is still fully visible (one heatmap file per unit per
# panel), it's just reorganised into subset/method subdirectories.

run_subset <- function(filter_expr, subset_name, method = "pearson") {
    method_lab <- tools::toTitleCase(method)
    sub_dir <- file.path(out_dir, method, subset_name)
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)

    d_sub <- df_all %>% filter(!!filter_expr)

    n_part <- length(unique(d_sub$participant_id))
    cat(sprintf("\n--- [%s] Subset '%s': %d participants ---\n", method_lab, subset_name, n_part))
    if (n_part < 10) {
        cat("  Too few participants — skipping\n")
        return(invisible(NULL))
    }

    res_gene <- expand_grid(gene = gene_keep, unit = units, outcome = names(bp_outcomes)) %>%
        pmap_dfr(function(gene, unit, outcome) {
            d <- d_sub %>% filter(gene == !!gene, unit == !!unit)
            r <- cor_one(d, outcome, method = method)
            if (is.null(r)) return(NULL)
            tibble(gene = gene, unit = unit, outcome = outcome) %>% bind_cols(r)
        }) %>%
        fdr_per_group() %>%
        arrange(outcome, unit, pval)

    write.csv2(res_gene, file.path(sub_dir, "correlations_per_gene_by_unit.csv"), row.names = FALSE)
    cat(sprintf("  Saved correlations_per_gene_by_unit.csv — %d rows (%d hits at q<0.05)\n",
                nrow(res_gene), sum(res_gene$qval < 0.05, na.rm = TRUE)))

    # Order genes by mean |r| across units/outcomes, most-associated at top.
    gene_order <- res_gene %>%
        group_by(gene) %>%
        summarise(mean_abs_r = mean(abs(r), na.rm = TRUE)) %>%
        arrange(desc(mean_abs_r)) %>%
        pull(gene)

    for (u in units) {
        for (g in outcome_groups) {
            if (nrow(res_gene %>% filter(unit == u, outcome %in% g$outcomes)) > 0) {
                make_pergene_heatmap(res_gene, g$outcomes, g$title, g$file, gene_order, u, sub_dir, method_lab)
            }
        }
    }
    cat(sprintf("  Saved plots to %s/\n", sub_dir))

    res_gene %>% mutate(method = method, subset = subset_name, .before = 1)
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

write.csv2(res_all_subsets, file.path(out_dir, "correlations_per_gene_all_subsets.csv"), row.names = FALSE)
cat(sprintf("\nSaved correlations_per_gene_all_subsets.csv — %d rows\n", nrow(res_all_subsets)))

cat("\nTop hits overall (q < 0.05, Pearson, subset = all):\n")
print(res_all_subsets %>% filter(method == "pearson", subset == "all", qval < 0.05) %>% arrange(qval), n = Inf)

message(sprintf("\nDone. Results written to %s/", out_dir))
