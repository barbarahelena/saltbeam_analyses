# Microbiome as predictor of BP response to salt — SALT-3 Healthy + BEAM Placebo
# PER-PROTOCOL (post-hoc)
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: does baseline gut microbiome predict BP rise on a high-salt diet?
#
# Design: one row per participant (wide format)
#   outcome  = delta_BP  = BP_high − BP_low
#   predictor = log2(species at low-salt baseline + 0.01)
#   model     = lm(delta_BP ~ x + Age + sex + study)
#
# SALT-3 Healthy: low = LSD, high = HSD
# BEAM Placebo:   low = V2,  high = V4
#
# Per-protocol restriction (same as 1_combined_saltanalysis.R): participants
# without a confirmed positive achieved 24h urine sodium delta are excluded
# before the BP models are fit. Affects BEAM only — SALT-3's diet achieves a
# positive delta in essentially everyone, while only 5/10 BEAM participants
# with paired 24h urine data show a positive delta.
#
# BP outcomes: office SBP, DBP, MAP; 24h ABPM SBP, DBP; PWV (SALT-3 only)
# Baseline abundance is CLR-transformed (per study, over its full composition,
# incl. unclassified GGB bins); FDR is applied once per outcome across all
# species tested (no splitting by effect direction)

library(tidyverse)
library(ggthemes)
library(ggpubr)
library(ggsci)

clr_pseudo <- 0.01

# Centered log-ratio over the full composition (all species incl. unclassified
# GGB bins) so the per-sample geometric mean reflects the true simplex.
clr_transform_wide <- function(wide_df, id_col) {
    species_cols <- setdiff(names(wide_df), id_col)
    log_mat <- log2(as.matrix(wide_df[, species_cols]) + clr_pseudo)
    clr_mat <- log_mat - rowMeans(log_mat)
    bind_cols(wide_df[id_col], as_tibble(clr_mat))
}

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

dir.create("results/microbiome/bp_microbiome", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — SALT-3 HEALTHY
# ══════════════════════════════════════════════════════════════════════════════

demo_salt <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit == "LSD", !is.na(sample_id), diagnosis_group == "Healthy") %>%
    select(participant_id, Age, sex)

# Compute delta BP: HSD − LSD, one row per participant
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

# Baseline microbiome (LSD)
mp_salt_raw <- read_tsv("data/processed_data/metaphlan_salt.txt",
                        show_col_types = FALSE)

mp_salt_raw_abund <- mp_salt_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    filter(grepl("_LSD$", sample_id)) %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0) %>%
    mutate(participant_id = str_remove(sample_id, "_LSD$") %>%
               str_replace("^S", "SALT3_")) %>%
    select(-sample_id)

mp_salt <- clr_transform_wide(mp_salt_raw_abund, "participant_id")

salt_wide <- bp_salt_wide %>%
    inner_join(demo_salt, by = "participant_id") %>%
    inner_join(mp_salt,   by = "participant_id") %>%
    mutate(study = "SALT-3")

cat(sprintf("SALT-3 Healthy — %d participants\n", nrow(salt_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — BEAM PLACEBO
# ══════════════════════════════════════════════════════════════════════════════

demo_beam <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Age, sex = Sex)

# Office BP: delta = V4 − V2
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

# ABPM: delta = V4 − V2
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

# Baseline microbiome (V2)
mp_beam_raw <- read_tsv("data/processed_data/metaphlan_beam.txt",
                        show_col_types = FALSE)

mp_beam_raw_abund <- mp_beam_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    filter(grepl("_V2$", sample_id)) %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0) %>%
    mutate(participant_id = str_remove(sample_id, "_V2$")) %>%
    select(-sample_id)

mp_beam <- clr_transform_wide(mp_beam_raw_abund, "participant_id")

beam_wide <- bp_beam_wide %>%
    inner_join(demo_beam, by = "participant_id") %>%
    inner_join(mp_beam,   by = "participant_id") %>%
    mutate(study = "BEAM")

cat(sprintf("BEAM Placebo   — %d participants\n", nrow(beam_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# PER-PROTOCOL FILTER — confirmed salt exposure
# ══════════════════════════════════════════════════════════════════════════════
# Same achieved-delta logic as 1_combined_saltanalysis.R (SALT-3: HSD-LSD 24h
# urine sodium from the raw export; BEAM: V4-V2, Volume x UrineSodium).

salt3_delta <- read_delim("data/SALT/SALT-3_export_20250912.csv", delim = ";",
                          show_col_types = FALSE, locale = locale(encoding = "UTF-8")) %>%
    transmute(participant_id    = paste0("SALT3_", `Participant Id`),
              achieved_delta_na = as.numeric(hs_ur24_sodium) - as.numeric(ls_ur24_sodium)) %>%
    filter(!is.na(achieved_delta_na))

beam_delta <- readRDS("data/BEAM/urinesamples.RDS") %>%
    select(ID, visit, Volume) %>%
    inner_join(readRDS("data/BEAM/lab_results.RDS") %>% select(ID, visit, UrineSodium),
               by = c("ID", "visit")) %>%
    filter(visit %in% c("V2", "V4")) %>%
    mutate(total_ur24_na = Volume / 1000 * UrineSodium) %>%
    select(participant_id = ID, visit, total_ur24_na) %>%
    pivot_wider(names_from = visit, values_from = total_ur24_na) %>%
    filter(!is.na(V2), !is.na(V4)) %>%
    transmute(participant_id, achieved_delta_na = V4 - V2)

pp_ids <- bind_rows(salt3_delta, beam_delta) %>%
    filter(achieved_delta_na > 0) %>%
    pull(participant_id)

cat(sprintf("\nPer-protocol filter — SALT-3: %d/%d kept | BEAM: %d/%d kept\n",
            sum(salt_wide$participant_id %in% pp_ids), nrow(salt_wide),
            sum(beam_wide$participant_id %in% pp_ids), nrow(beam_wide)))

salt_wide <- salt_wide %>% filter(participant_id %in% pp_ids)
beam_wide <- beam_wide %>% filter(participant_id %in% pp_ids)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — COMBINE
# ══════════════════════════════════════════════════════════════════════════════

delta_cols   <- c("delta_sys_bp", "delta_dia_bp", "delta_MAP",
                  "delta_abpm_sys", "delta_abpm_dia", "delta_PWV")
meta_cols    <- c("participant_id", "study", "Age", "sex")
species_salt <- setdiff(names(mp_salt), "participant_id")
species_beam <- setdiff(names(mp_beam), "participant_id")
species_common <- intersect(species_salt, species_beam)
species_common <- species_common[!grepl("^s__GGB", species_common)]

cat(sprintf("Species — SALT-3: %d | BEAM: %d | common: %d\n",
            length(species_salt), length(species_beam), length(species_common)))

df_clr <- bind_rows(
    salt_wide %>% select(all_of(c(meta_cols, delta_cols, species_common))),
    beam_wide %>% select(all_of(c(meta_cols, delta_cols, species_common)))
) %>%
    mutate(study = factor(study, levels = c("SALT-3", "BEAM")))

cat(sprintf("Combined — %d participants total\n", nrow(df_clr)))

# ── Prevalence filter ──────────────────────────────────────────────────────────
# Uses raw baseline abundance (not the CLR values) so the filter stays
# independent of the transform used for testing.
df_raw <- bind_rows(
    mp_salt_raw_abund %>% select(participant_id, all_of(species_common)) %>%
        left_join(salt_wide %>% select(participant_id, study), by = "participant_id"),
    mp_beam_raw_abund %>% select(participant_id, all_of(species_common)) %>%
        left_join(beam_wide %>% select(participant_id, study), by = "participant_id")
)

abund_thr <- 0.05
prev_thr  <- 0.20

pass <- vapply(species_common, function(sp)
    sum(df_raw[[sp]] > abund_thr, na.rm = TRUE) / nrow(df_raw) >= prev_thr,
    logical(1))
species_keep <- species_common[pass]
cat(sprintf("Species after prevalence filter: %d / %d\n",
            length(species_keep), length(species_common)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — LINEAR MODEL LOOP
# ══════════════════════════════════════════════════════════════════════════════

bp_outcomes <- list(
    delta_sys_bp   = "ΔSBP (office, mmHg)",
    delta_dia_bp   = "ΔDBP (office, mmHg)",
    delta_MAP      = "ΔMAP (office, mmHg)",
    delta_abpm_sys = "Δ24h SBP (ABPM, mmHg)",
    delta_abpm_dia = "Δ24h DBP (ABPM, mmHg)",
    delta_PWV      = "ΔPWV (m/s)"
)

# model: delta_BP ~ x + Age + sex + study
# key coefficient: x

p_col       <- "Pr(>|t|)"
all_results <- list()

for (bp_var in names(bp_outcomes)) {
    cat(sprintf("\nRunning lm — %s...\n", bp_var))
    lm_list <- list()

    for (sp in species_keep) {
        df_clr$y <- df_clr[[bp_var]]
        df_clr$x <- df_clr[[sp]]

        if (sum(!is.na(df_clr$y)) < 10) next

        fit <- tryCatch(
            lm(y ~ x + Age + sex + study, data = df_clr),
            error = function(e) NULL
        )
        if (is.null(fit)) next

        coef_tab <- summary(fit)$coefficients
        if (!p_col %in% colnames(coef_tab)) next

        x_row <- grep("^x$", rownames(coef_tab))
        if (length(x_row) == 0) next

        lm_list[[length(lm_list) + 1]] <- tibble(
            species    = sp,
            Tax        = gsub("_", " ", sub("s__", "", sp)),
            bp_outcome = bp_var,
            estimate   = round(coef_tab[x_row, "Estimate"], 4),
            se         = round(coef_tab[x_row, "Std. Error"], 4),
            ci_low     = round(coef_tab[x_row, "Estimate"] - 1.96 * coef_tab[x_row, "Std. Error"], 4),
            ci_high    = round(coef_tab[x_row, "Estimate"] + 1.96 * coef_tab[x_row, "Std. Error"], 4),
            pval       = round(coef_tab[x_row, p_col], 5)
        )
    }

    if (length(lm_list) == 0) {
        cat("  No models fitted — skipping\n")
        next
    }

    res <- bind_rows(lm_list) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        arrange(pval)

    all_results[[bp_var]] <- res
    write.csv2(res,
               sprintf("results/microbiome/bp_microbiome/lm_%s.csv", bp_var),
               row.names = FALSE)
    cat(sprintf("  Saved lm_%s.csv — %d species, %d significant (p<0.05)\n",
                bp_var, nrow(res), sum(res$pval < 0.05, na.rm = TRUE)))
}

res_combined <- bind_rows(all_results)
write.csv2(res_combined, "results/microbiome/bp_microbiome/lm_all_outcomes.csv",
           row.names = FALSE)
cat(sprintf("\nSaved lm_all_outcomes.csv — %d rows total\n", nrow(res_combined)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# x = log2(baseline species), y = delta BP. Points coloured by study.

study_shapes <- c("SALT-3" = 16, "BEAM" = 17)

make_scatter <- function(df, sp, taxname, bp_var, bp_label, pval, qval) {
    df$x <- df[[sp]]
    df$y <- df[[bp_var]]
    df   <- df %>% filter(!is.na(x) & !is.na(y))

    ggplot(df, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(aes(shape = study), colour = "grey30", size = 1.8, alpha = 0.8) +
        scale_shape_manual(values = study_shapes, name = "Study") +
        labs(
            title    = taxname,
            subtitle = sprintf("%s | p = %s, q = %s", bp_label, fmt_p(pval), fmt_p(qval)),
            x        = "CLR abundance (baseline)",
            y        = bp_label
        ) +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)],
                    nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 4.5, height = nr * 3.5, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

for (bp_var in names(all_results)) {
    res      <- all_results[[bp_var]]
    bp_label <- bp_outcomes[[bp_var]]

    sig_pos <- res %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
    sig_neg <- res %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)

    cat(sprintf("\n%s — positive: %d, negative: %d\n",
                bp_var, nrow(sig_pos), nrow(sig_neg)))

    if (nrow(sig_pos) > 0) {
        plist <- lapply(seq_len(nrow(sig_pos)), function(i)
            make_scatter(df_clr, sig_pos$species[i], sig_pos$Tax[i],
                         bp_var, bp_label, sig_pos$pval[i], sig_pos$qval[i]))
        arrange_and_save(
            plist,
            sprintf("results/microbiome/bp_microbiome/scatter_%s_positive.pdf", bp_var)
        )
    }

    if (nrow(sig_neg) > 0) {
        plist <- lapply(seq_len(nrow(sig_neg)), function(i)
            make_scatter(df_clr, sig_neg$species[i], sig_neg$Tax[i],
                         bp_var, bp_label, sig_neg$pval[i], sig_neg$qval[i]))
        arrange_and_save(
            plist,
            sprintf("results/microbiome/bp_microbiome/scatter_%s_negative.pdf", bp_var)
        )
    }
}

message("\nDone. Results written to results/microbiome/bp_microbiome/")
