# Osmoadaptation gene load as predictor of BP response to salt — SALT-3
# Healthy + BEAM Placebo, ITT (all participants)
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: does a participant's baseline gut-microbiome osmoadaptation gene
# load predict how much their BP rises on a high-salt diet?
#
# Design: one row per participant (wide format), same convention as
# 2_bp_microbiome_salt3.R —
#   outcome    = delta_BP = BP_high - BP_low
#   predictors = baseline (low-salt) osmoadaptation gene load, two metrics:
#                gene_load      = log10(summed RPKM across the gene panel + pseudocount)
#                                 — total functional abundance ("how much")
#                gene_richness  = count of distinct genes detected (>0 RPKM)
#                                 — breadth of the repertoire ("how many")
#   model      = lm(delta_BP ~ x + Age + sex + study)
#
# Gene panel: same pooled-detection filter (>=10% of samples, pooled across
# both studies) as 3_saltgenes_persample.R, re-derived independently here so
# this script doesn't depend on that one's in-memory objects — so both
# scripts test/summarise the same set of osmoadaptation genes.
#
# SALT-3 Healthy: low = LSD, high = HSD
# BEAM Placebo:   low = V2,  high = V4
#
# BP outcomes: office SBP, DBP, MAP; 24h ABPM SBP, DBP; PWV (SALT-3 only)
# FDR is applied once per predictor, across the 6 BP outcomes tested.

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

dir.create("results/2_trials/combined/bp_saltgenes", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — OSMOADAPTATION GENE LOAD (baseline, low-salt)
# ══════════════════════════════════════════════════════════════════════════════
# Same construction as 3_saltgenes_persample.R: samples x genes, pooled
# across studies, pooled-detection filter (>=10% of samples).

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

read_gene_profile <- function(path) {
    read_tsv(path, show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "sample_id", values_to = "value") %>%
        pivot_wider(names_from = gene, values_from = value)
}

genes_salt <- read_gene_profile("data/SALT/profile_gene_counts.tsv")
genes_beam <- read_gene_profile("data/BEAM/profile_gene_counts.tsv")

df_genes <- bind_rows(genes_salt, genes_beam)
min_precision <- 0.7
genes_low_prec <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond", family %in% names(df_genes), precision < min_precision) %>%
    pull(family)
df_genes      <- df_genes %>% select(-all_of(genes_low_prec))
gene_cols_all <- setdiff(names(df_genes), "sample_id")
cat(sprintf("Dropped %d gene(s) with DIAMOND precision < %.1f: %s\n", length(genes_low_prec),
            min_precision, paste(sort(genes_low_prec), collapse = ", ")))
cat(sprintf("Gene panel after precision filter: %d\n", length(gene_cols_all)))
mat_full <- df_genes %>% column_to_rownames("sample_id")

gene_meta <- tibble(sample_id = rownames(mat_full)) %>%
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
        !is.na(salt_condition)   # drops V5 and any unmatched
    )

# Require each participant to have both low and high (same paired-cohort
# convention as 3_saltgenes_persample.R), even though only the low-salt
# sample is used for the load score below — keeps the participant set
# identical to that script's.
paired_ids <- gene_meta %>%
    group_by(participant_id) %>%
    filter(any(salt_condition == "low") & any(salt_condition == "high")) %>%
    pull(participant_id) %>%
    unique()

gene_meta <- gene_meta %>% filter(participant_id %in% paired_ids)
mat <- mat_full[gene_meta$sample_id, ]

detect_thr <- 0.10
gene_prev <- vapply(gene_cols_all, function(g)
    sum(mat[[g]] > 0, na.rm = TRUE) / nrow(mat), numeric(1))
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of pooled samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

baseline_meta <- gene_meta %>% filter(salt_condition == "low")
mat_baseline  <- mat[baseline_meta$sample_id, gene_keep]
mat_baseline[is.na(mat_baseline)] <- 0  # NA = not detected in this sample, i.e. zero abundance

gene_load_raw <- rowSums(mat_baseline)

# Pseudocount: half the smallest observed non-zero gene load across
# participants, rather than an arbitrary fixed constant.
log_pseudo <- min(gene_load_raw[gene_load_raw > 0]) / 2

gene_load_tbl <- tibble(
    participant_id = baseline_meta$participant_id,
    gene_load_raw  = gene_load_raw,
    gene_richness  = rowSums(mat_baseline > 0)
) %>%
    mutate(gene_load = log10(gene_load_raw + log_pseudo)) %>%
    select(participant_id, gene_load, gene_richness)

cat(sprintf("Baseline gene load computed for %d participants (%d genes)\n",
            nrow(gene_load_tbl), length(gene_keep)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — DELTA BP — SALT-3 HEALTHY
# ══════════════════════════════════════════════════════════════════════════════

demo_salt <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit == "LSD", !is.na(sample_id), diagnosis_group == "Healthy") %>%
    select(participant_id, Age, sex)

bp_salt_wide <- readRDS("data/processed_data/SALT3_long_bp.rds") %>%
    filter(visit %in% c("LSD", "HSD")) %>%
    select(participant_id, visit,
           sys_bp  = mean_sys_bp,
           dia_bp  = mean_dia_bp,
           MAP,
           abpm_sys = mean_24h_sys_ABPM,
           abpm_dia = mean_24h_dia_ABPM,
           PWV) %>%
    pivot_wider(names_from = visit,
                values_from = c(sys_bp, dia_bp, MAP, abpm_sys, abpm_dia, PWV)) %>%
    transmute(
        participant_id,
        delta_sys_bp   = sys_bp_HSD   - sys_bp_LSD,
        delta_dia_bp   = dia_bp_HSD   - dia_bp_LSD,
        delta_MAP      = MAP_HSD      - MAP_LSD,
        delta_abpm_sys = abpm_sys_HSD - abpm_sys_LSD,
        delta_abpm_dia = abpm_dia_HSD - abpm_dia_LSD,
        delta_PWV      = PWV_HSD      - PWV_LSD
    )

salt_wide <- bp_salt_wide %>%
    inner_join(demo_salt, by = "participant_id") %>%
    mutate(study = "SALT-3")

cat(sprintf("SALT-3 Healthy — %d participants (BP + demographics)\n", nrow(salt_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — DELTA BP — BEAM PLACEBO
# ══════════════════════════════════════════════════════════════════════════════

demo_beam <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Age, sex = Sex)

bp_office_beam <- readRDS("data/BEAM/officebp_summary.RDS") %>%
    filter(visit %in% c("V2", "V4")) %>%
    rename(participant_id = ID) %>%
    mutate(MAP = (Systolic + 2 * Diastolic) / 3) %>%
    select(participant_id, visit, sys_bp = Systolic, dia_bp = Diastolic, MAP) %>%
    pivot_wider(names_from = visit, values_from = c(sys_bp, dia_bp, MAP)) %>%
    transmute(
        participant_id,
        delta_sys_bp = sys_bp_V4 - sys_bp_V2,
        delta_dia_bp = dia_bp_V4 - dia_bp_V2,
        delta_MAP    = MAP_V4    - MAP_V2
    )

bp_abpm_beam <- readRDS("data/BEAM/abpm_total.RDS") %>%
    filter(visit %in% c("V2", "V4")) %>%
    rename(participant_id = ID) %>%
    select(participant_id, visit,
           abpm_sys = Total_systolic_Mean,
           abpm_dia = Total_diastolic_Mean) %>%
    pivot_wider(names_from = visit, values_from = c(abpm_sys, abpm_dia)) %>%
    transmute(
        participant_id,
        delta_abpm_sys = abpm_sys_V4 - abpm_sys_V2,
        delta_abpm_dia = abpm_dia_V4 - abpm_dia_V2
    )

bp_beam_wide <- bp_office_beam %>%
    left_join(bp_abpm_beam, by = "participant_id") %>%
    mutate(delta_PWV = NA_real_)

beam_wide <- bp_beam_wide %>%
    inner_join(demo_beam, by = "participant_id") %>%
    mutate(study = "BEAM")

cat(sprintf("BEAM Placebo   — %d participants (BP + demographics)\n", nrow(beam_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — COMBINE
# ══════════════════════════════════════════════════════════════════════════════

delta_cols <- c("delta_sys_bp", "delta_dia_bp", "delta_MAP",
                "delta_abpm_sys", "delta_abpm_dia", "delta_PWV")
meta_cols  <- c("participant_id", "study", "Age", "sex")

bp_wide <- bind_rows(
    salt_wide %>% select(all_of(c(meta_cols, delta_cols))),
    beam_wide %>% select(all_of(c(meta_cols, delta_cols)))
)

df_all <- bp_wide %>%
    inner_join(gene_load_tbl, by = "participant_id") %>%
    mutate(study = factor(study, levels = c("SALT-3", "BEAM")))

cat(sprintf("Combined — %d participants with both BP and gene-load data (SALT-3: %d, BEAM: %d)\n",
            nrow(df_all), sum(df_all$study == "SALT-3"), sum(df_all$study == "BEAM")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — LINEAR MODEL LOOP
# ══════════════════════════════════════════════════════════════════════════════
# model: delta_BP ~ x + Age + sex + study ; key coefficient: x

bp_outcomes <- list(
    delta_sys_bp   = "ΔSBP (office, mmHg)",
    delta_dia_bp   = "ΔDBP (office, mmHg)",
    delta_MAP      = "ΔMAP (office, mmHg)",
    delta_abpm_sys = "Δ24h SBP (ABPM, mmHg)",
    delta_abpm_dia = "Δ24h DBP (ABPM, mmHg)",
    delta_PWV      = "ΔPWV (m/s)"
)

predictors <- list(
    gene_load     = "log10 total osmoadaptation gene abundance (baseline)",
    gene_richness = "Osmoadaptation gene richness, count (baseline)"
)

p_col       <- "Pr(>|t|)"
all_results <- list()

for (pred_name in names(predictors)) {
    cat(sprintf("\nRunning lm — predictor: %s...\n", pred_name))
    res_list <- list()

    for (bp_var in names(bp_outcomes)) {
        df_all$y <- df_all[[bp_var]]
        df_all$x <- df_all[[pred_name]]

        if (sum(!is.na(df_all$y) & !is.na(df_all$x)) < 10) next

        fit <- tryCatch(
            lm(y ~ x + Age + sex + study, data = df_all),
            error = function(e) NULL
        )
        if (is.null(fit)) next

        coef_tab <- summary(fit)$coefficients
        if (!p_col %in% colnames(coef_tab)) next

        x_row <- grep("^x$", rownames(coef_tab))
        if (length(x_row) == 0) next

        res_list[[bp_var]] <- tibble(
            predictor  = pred_name,
            bp_outcome = bp_var,
            n          = sum(!is.na(df_all$y) & !is.na(df_all$x)),
            estimate   = round(coef_tab[x_row, "Estimate"], 4),
            se         = round(coef_tab[x_row, "Std. Error"], 4),
            ci_low     = round(coef_tab[x_row, "Estimate"] - 1.96 * coef_tab[x_row, "Std. Error"], 4),
            ci_high    = round(coef_tab[x_row, "Estimate"] + 1.96 * coef_tab[x_row, "Std. Error"], 4),
            pval       = round(coef_tab[x_row, p_col], 5)
        )
    }

    if (length(res_list) == 0) {
        cat("  No models fitted — skipping\n")
        next
    }

    res <- bind_rows(res_list) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        arrange(pval)

    all_results[[pred_name]] <- res
    write.csv2(res, sprintf("results/2_trials/combined/bp_saltgenes/lm_%s.csv", pred_name),
               row.names = FALSE)
    cat(sprintf("  Saved lm_%s.csv — %d outcomes tested, %d significant (p<0.05), %d (q<0.05)\n",
                pred_name, nrow(res), sum(res$pval < 0.05), sum(res$qval < 0.05)))
}

res_combined <- bind_rows(all_results)
write.csv2(res_combined, "results/2_trials/combined/bp_saltgenes/lm_all_results.csv", row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res_combined)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# x = baseline gene load / richness, y = delta BP. Points coloured by study.
# One panel per predictor, all 6 BP outcomes together (no multiple-testing
# split into significant/non-significant — only 6 outcomes per predictor).

study_shapes <- c("SALT-3" = 16, "BEAM" = 17)

make_scatter <- function(df, x_col, x_lab, bp_var, bp_label, pval, qval) {
    df$x <- df[[x_col]]
    df$y <- df[[bp_var]]
    df   <- df %>% filter(!is.na(x) & !is.na(y))

    ggplot(df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(aes(shape = study), colour = "grey30", size = 1.8, alpha = 0.8) +
        scale_shape_manual(values = study_shapes, name = "Study") +
        labs(
            title    = bp_label,
            subtitle = sprintf("p = %s", fmt_p(pval)),
            x        = x_lab,
            y        = bp_label
        ) +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)],
                    nrow = nr, ncol = nc,
                    common.legend = TRUE, legend = "bottom")
    ggsave(pl, filename = filename,
           width = nc * 4.5, height = nr * 4, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

for (pred_name in names(all_results)) {
    res   <- all_results[[pred_name]]
    x_lab <- predictors[[pred_name]]

    plist <- lapply(names(bp_outcomes), function(bp_var) {
        row <- res %>% filter(bp_outcome == bp_var)
        pval <- if (nrow(row) == 1) row$pval else NA_real_
        qval <- if (nrow(row) == 1) row$qval else NA_real_
        make_scatter(df_all, pred_name, x_lab, bp_var, bp_outcomes[[bp_var]], pval, qval)
    })

    arrange_and_save(plist,
        sprintf("results/2_trials/combined/bp_saltgenes/scatter_%s_all_outcomes.pdf", pred_name))
    cat(sprintf("Saved: scatter_%s_all_outcomes.pdf\n", pred_name))
}

message("\nDone. Results written to results/2_trials/combined/bp_saltgenes/")
