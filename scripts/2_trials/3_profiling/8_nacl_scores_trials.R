# Osmotolerant and osmosensitive gene sums, and their ratio — SALT-3 + BEAM
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: the public-metagenome scores of scripts/nacl_scores.R, in the two
# salt trials. Three parts:
#   A. at baseline (low salt), do the scores correlate with BP, RAAS and
#      urinary sodium?
#   B. does a high-salt period shift the scores?
#   C. does the within-person shift go with the salt-induced BP rise and with
#      the rise in urinary sodium, and does the baseline score predict the
#      BP rise?
#
# Scores: the five of scripts/nacl_scores.R on all 22 genes the v11 profile
# reports. Samples with < 2M profiled reads are dropped (the public rule;
# all SALT-3 samples reach the 10M cap, BEAM has shallower ones). Analysis
# scale: log10 sums, log2 ratio, one pseudocount per score over all trial
# samples so the two salt conditions share a scale.
#
# Salt conditions, as in 3_saltgenes_persample.R:
#   low  = SALT-3 LSD | BEAM V2 (baseline)
#   high = SALT-3 HSD | BEAM V4 (4 weeks of salt)
# BEAM's two arms (placebo, butyrate) both receive salt; only the placebo arm
# is used, so the V2 -> V4 change is the salt effect without butyrate.
#
# A. Population as 6c: SALT-3 all diagnosis groups + BEAM placebo, paired
#    participants, low-salt sample. Outcomes: office SBP/DBP (SALT-3: mean of
#    readings 2+3), 24h ABPM SBP/DBP/HR, renin, aldosterone, ARR (log10), 24h
#    urinary sodium. Spearman rho per study, and pooled after z-scoring score
#    and outcome within study (assays and diets differ between the trials).
#    FDR within each subset, across scores x outcomes.
# B. Population as 3_saltgenes_persample.R (paired, SALT-3 all groups + BEAM
#    placebo). lmer(score ~ salt + (1|participant)) per study, and pooled with
#    study as a fixed effect; paired Wilcoxon as a check. FDR within subset
#    across the five scores. The sodium sensitivity scores
#    (nacl_sodium_sens_cols) are tested here too, with their own FDR.
# C. Population as 6_bp_saltgenes_load.R: SALT-3 Healthy + BEAM placebo.
#    Spearman of delta score (high - low) vs delta BP (office SBP/DBP as in
#    script 6, 24h ABPM SBP/DBP) and delta 24h urinary sodium, per study and
#    pooled (within-study z). And lm(delta BP ~ baseline score_z + Age + sex +
#    study), the gene_load model of script 6 with the score as predictor.
#    FDR within each subset/analysis across scores x outcomes.

library(tidyverse)
library(ggthemes)
library(lme4)
library(lmerTest)

source("scripts/profile_detectors.R")
source("scripts/nacl_scores.R")

out_dir <- "results/2_trials/combined/nacl_scores"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_reads <- 2e6

theme_Publication <- function(base_size = 12, base_family = "sans") {
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.9), hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.7)),
            panel.background = element_rect(colour = NA, fill = NA),
            plot.background  = element_rect(colour = NA, fill = NA),
            panel.border     = element_rect(colour = NA),
            axis.title       = element_text(face = "bold", size = rel(0.8)),
            axis.line        = element_line(colour = "black"),
            panel.grid.major = element_line(colour = "#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.position  = "bottom",
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

sig_mark <- function(q, p) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*",
                                     p < 0.05 ~ "•", TRUE ~ "")
zs <- function(x) as.numeric(scale(x))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — SCORES PER SAMPLE
# ══════════════════════════════════════════════════════════════════════════════

sample_depth <- function(cohort) {
    rpm <- read_profile_matrix(cohort, "rpm") %>% pivot_longer(-gene, names_to = "sample_id", values_to = "rpm")
    raw <- read_profile_matrix(cohort, "raw") %>% pivot_longer(-gene, names_to = "sample_id", values_to = "raw")
    inner_join(rpm, raw, by = c("gene", "sample_id")) %>%
        filter(raw > 0, rpm > 0) %>%
        group_by(sample_id) %>%
        summarise(reads_profiled = median(raw / rpm * 1e6), .groups = "drop")
}

genes_wide <- bind_rows(read_trial_profile("SALT"), read_trial_profile("BEAM"))
genes <- setdiff(names(genes_wide), "sample_id")
sets  <- report_nacl_sets(nacl_gene_sets(genes))
write.csv2(sets, file.path(out_dir, "nacl_gene_sets.csv"), row.names = FALSE)

depth <- bind_rows(sample_depth("SALT"), sample_depth("BEAM"))
shallow <- depth %>% filter(reads_profiled < min_reads)
cat(sprintf("Samples dropped for < %.0fM profiled reads: %d (%s)\n", min_reads / 1e6,
            nrow(shallow), paste(shallow$sample_id, collapse = ", ")))

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>% pull(ID)

scores <- genes_wide %>%
    filter(!sample_id %in% shallow$sample_id) %>%
    add_nacl_scores(genes, sets) %>%
    select(sample_id, all_of(c(nacl_score_cols, nacl_sodium_sens_cols))) %>%
    nacl_to_log() %>%
    mutate(study = if_else(grepl("^BEAM_", sample_id), "BEAM", "SALT-3"),
           participant_id = if_else(study == "BEAM", str_remove(sample_id, "_V[0-9]+$"),
                                    str_remove(sample_id, "_(HSD|LSD)$") %>% str_replace("^S", "SALT3_")),
           condition_raw = str_extract(sample_id, "(V[0-9]+|HSD|LSD)$"),
           salt = case_when(condition_raw %in% c("LSD", "V2") ~ "low",
                            condition_raw %in% c("HSD", "V4") ~ "high")) %>%
    filter(study == "SALT-3" | participant_id %in% beam_placebo, !is.na(salt))

paired_ids <- scores %>% group_by(participant_id) %>%
    filter(all(c("low", "high") %in% salt)) %>% pull(participant_id) %>% unique()
scores <- scores %>% filter(participant_id %in% paired_ids) %>%
    mutate(salt = factor(salt, levels = c("low", "high")),
           study = factor(study, levels = c("SALT-3", "BEAM")))
write.csv2(scores, file.path(out_dir, "scores_per_sample.csv"), row.names = FALSE)

cat(sprintf("Paired participants: %d (SALT-3 %d, BEAM placebo %d)\n", length(paired_ids),
            n_distinct(scores$participant_id[scores$study == "SALT-3"]),
            n_distinct(scores$participant_id[scores$study == "BEAM"])))

diagnosis <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit == "LSD") %>% distinct(participant_id, diagnosis_group, Age, sex) %>%
    mutate(sex = as.character(sex))
demo <- bind_rows(
    diagnosis %>% select(participant_id, Age, sex),
    readRDS("data/BEAM/demographics_BEAM.RDS") %>%
        transmute(participant_id = ID, Age, sex = as.character(Sex))
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — CLINICAL DATA PER PARTICIPANT AND CONDITION
# ══════════════════════════════════════════════════════════════════════════════

# Urinary sodium, mmol/24h. SALT-3: ur24_sodium at LSD/HSD. BEAM: urine
# sodium concentration x 24h volume at V2/V4.
urine <- bind_rows(
    readRDS("data/processed_data/SALT3_long_labs.rds") %>%
        filter(visit %in% c("LSD", "HSD")) %>%
        transmute(participant_id, salt = if_else(visit == "LSD", "low", "high"),
                  urine_na = ur24_sodium),
    readRDS("data/BEAM/lab_results.RDS") %>%
        filter(visit %in% c("V2", "V4")) %>%
        select(ID, visit, UrineSodium) %>%
        inner_join(readRDS("data/BEAM/urinesamples.RDS") %>% select(ID, visit, Volume),
                   by = c("ID", "visit")) %>%
        transmute(participant_id = ID, salt = if_else(visit == "V2", "low", "high"),
                  urine_na = UrineSodium * Volume / 1000)
)

# A. baseline BP / RAAS — same definitions as 6c
bp_baseline <- bind_rows(
    readRDS("data/processed_data/SALT3_long_bp.rds") %>%
        filter(visit == "LSD") %>%
        transmute(participant_id,
                  SBP = (sys_bp_2 + sys_bp_3) / 2, DBP = (dia_bp_2 + dia_bp_3) / 2,
                  abpm_sys = mean_24h_sys_ABPM, abpm_dia = mean_24h_dia_ABPM,
                  abpm_hr = mean_24h_bpm_ABPM),
    readRDS("data/BEAM/officebp_summary.RDS") %>% filter(visit == "V2") %>%
        transmute(participant_id = ID, SBP = Systolic, DBP = Diastolic) %>%
        left_join(readRDS("data/BEAM/abpm_total.RDS") %>% filter(visit == "V2") %>%
                      transmute(participant_id = ID, abpm_sys = Total_systolic_Mean,
                                abpm_dia = Total_diastolic_Mean, abpm_hr = Total_HR_Mean),
                  by = "participant_id")
)
raas_baseline <- bind_rows(
    readxl::read_excel("data/SALT/dataset biomarkers compleet -LOD door 2 (MK).xlsx") %>%
        transmute(participant_id = paste0("SALT3_", str_pad(`Participant Id`, 3, pad = "0")),
                  renin = ls_renine, aldosterone = ls_aldosterone),
    readRDS("data/BEAM/reninaldo.RDS") %>% filter(visit == "V2") %>%
        transmute(participant_id = ID, renin = Renin, aldosterone = Aldosterone)
) %>%
    mutate(arr = aldosterone / renin,
           across(c(renin, aldosterone, arr), log10))

# C. delta BP — same definitions as script 6
delta_bp <- bind_rows(
    readRDS("data/processed_data/SALT3_long_bp.rds") %>%
        filter(visit %in% c("LSD", "HSD")) %>%
        select(participant_id, visit, sys = mean_sys_bp, dia = mean_dia_bp,
               asys = mean_24h_sys_ABPM, adia = mean_24h_dia_ABPM) %>%
        pivot_wider(names_from = visit, values_from = c(sys, dia, asys, adia)) %>%
        transmute(participant_id, d_SBP = sys_HSD - sys_LSD, d_DBP = dia_HSD - dia_LSD,
                  d_abpm_sys = asys_HSD - asys_LSD, d_abpm_dia = adia_HSD - adia_LSD),
    readRDS("data/BEAM/officebp_summary.RDS") %>% filter(visit %in% c("V2", "V4")) %>%
        select(participant_id = ID, visit, sys = Systolic, dia = Diastolic) %>%
        pivot_wider(names_from = visit, values_from = c(sys, dia)) %>%
        transmute(participant_id, d_SBP = sys_V4 - sys_V2, d_DBP = dia_V4 - dia_V2) %>%
        left_join(readRDS("data/BEAM/abpm_total.RDS") %>% filter(visit %in% c("V2", "V4")) %>%
                      select(participant_id = ID, visit, asys = Total_systolic_Mean,
                             adia = Total_diastolic_Mean) %>%
                      pivot_wider(names_from = visit, values_from = c(asys, adia)) %>%
                      transmute(participant_id, d_abpm_sys = asys_V4 - asys_V2,
                                d_abpm_dia = adia_V4 - adia_V2),
                  by = "participant_id")
)

outcome_labels <- c(
    SBP = "Office SBP", DBP = "Office DBP", abpm_sys = "24h SBP", abpm_dia = "24h DBP",
    abpm_hr = "24h HR", renin = "Renin", aldosterone = "Aldosterone", arr = "ARR",
    urine_na = "24h urine Na",
    d_SBP = "Change office SBP", d_DBP = "Change office DBP", d_abpm_sys = "Change 24h SBP",
    d_abpm_dia = "Change 24h DBP", d_urine_na = "Change 24h urine Na"
)

# Spearman of every score with every outcome, per study and pooled (within-
# study z of both). FDR within subset.
spearman_grid <- function(d, outcomes) {
    subsets <- list(`SALT-3` = d %>% filter(study == "SALT-3"),
                    BEAM = d %>% filter(study == "BEAM"),
                    Pooled = d %>% group_by(study) %>%
                        mutate(across(all_of(c(nacl_score_cols, outcomes)), zs)) %>% ungroup())
    imap_dfr(subsets, function(dd, sub) {
        expand_grid(score = nacl_score_cols, outcome = outcomes) %>%
            pmap_dfr(function(score, outcome) {
                ok <- complete.cases(dd[[score]], dd[[outcome]])
                if (sum(ok) < 8) return(NULL)
                t <- suppressWarnings(cor.test(dd[[score]][ok], dd[[outcome]][ok],
                                               method = "spearman", exact = FALSE))
                tibble(subset = sub, score = score, outcome = outcome, n = sum(ok),
                       rho = unname(t$estimate), pval = t$p.value)
            }) %>%
            mutate(qval = p.adjust(pval, "fdr"))
    }) %>%
        mutate(sig = sig_mark(qval, pval))
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — A. BASELINE CORRELATIONS
# ══════════════════════════════════════════════════════════════════════════════

base_out <- c("SBP", "DBP", "abpm_sys", "abpm_dia", "abpm_hr", "renin", "aldosterone",
              "arr", "urine_na")
df_base <- scores %>% filter(salt == "low") %>%
    left_join(bp_baseline, by = "participant_id") %>%
    left_join(raas_baseline, by = "participant_id") %>%
    left_join(urine %>% filter(salt == "low") %>% select(-salt), by = "participant_id")

res_a <- spearman_grid(df_base, base_out)
write.csv2(res_a, file.path(out_dir, "A_baseline_spearman.csv"), row.names = FALSE)

cat("\n=== A. Baseline Spearman — p < 0.05 ===\n")
print(as.data.frame(res_a %>% filter(pval < 0.05) %>% arrange(subset, pval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — B. SALT EFFECT ON THE SCORES
# ══════════════════════════════════════════════════════════════════════════════

fit_salt <- function(d, score, pooled) {
    d$y <- d[[score]]
    form <- if (pooled) y ~ salt + study + (1 | participant_id) else y ~ salt + (1 | participant_id)
    m <- lmer(form, data = d)
    ct <- summary(m)$coefficients
    w <- d %>% select(participant_id, salt, y) %>%
        pivot_wider(names_from = salt, values_from = y) %>% drop_na()
    wt <- suppressWarnings(wilcox.test(w$high, w$low, paired = TRUE, exact = FALSE))
    tibble(score = score, n_participants = nrow(w),
           median_low = median(w$low), median_high = median(w$high),
           estimate = ct["salthigh", "Estimate"], se = ct["salthigh", "Std. Error"],
           ci_low = estimate - 1.96 * se, ci_high = estimate + 1.96 * se,
           pval = ct["salthigh", "Pr(>|t|)"], p_wilcoxon = wt$p.value)
}

b_scores <- c(nacl_score_cols, nacl_sodium_sens_cols)
res_b <- bind_rows(
    map_dfr(b_scores, ~ fit_salt(scores %>% filter(study == "SALT-3"), .x, FALSE)) %>%
        mutate(subset = "SALT-3"),
    map_dfr(b_scores, ~ fit_salt(scores %>% filter(study == "BEAM"), .x, FALSE)) %>%
        mutate(subset = "BEAM placebo"),
    map_dfr(b_scores, ~ fit_salt(scores, .x, TRUE)) %>% mutate(subset = "Pooled")
) %>%
    mutate(sensitivity = score %in% nacl_sodium_sens_cols) %>%
    group_by(subset, sensitivity) %>% mutate(qval = p.adjust(pval, "fdr")) %>% ungroup() %>%
    mutate(sig = sig_mark(qval, pval)) %>%
    relocate(subset)
write.csv2(res_b, file.path(out_dir, "B_salt_effect_lmm.csv"), row.names = FALSE)

cat("\n=== B. High vs low salt (estimate: log10 units; ratio in log2) ===\n")
print(as.data.frame(res_b %>% select(subset, score, n_participants, median_low, median_high,
                                     estimate, ci_low, ci_high, pval, p_wilcoxon, qval)),
      row.names = FALSE, digits = 3)

# Sanity check that the salt periods worked: urinary sodium low vs high.
cat("\nUrinary sodium (mmol/24h), median low -> high:\n")
print(urine %>% filter(participant_id %in% paired_ids) %>%
          mutate(study = if_else(grepl("^BEAM", participant_id), "BEAM", "SALT-3")) %>%
          group_by(study, salt) %>% summarise(median = median(urine_na, na.rm = TRUE),
                                             n = sum(!is.na(urine_na)), .groups = "drop"))

p_b <- scores %>%
    select(participant_id, study, salt, nacl_ratio, nacl_up, nacl_down) %>%
    pivot_longer(c(nacl_ratio, nacl_up, nacl_down), names_to = "score") %>%
    mutate(score = factor(nacl_score_labels[score], levels = nacl_score_labels)) %>%
    ggplot(aes(salt, value)) +
    geom_line(aes(group = participant_id), colour = "grey70", linewidth = 0.3) +
    geom_boxplot(aes(fill = salt), width = 0.4, outlier.shape = NA, alpha = 0.8) +
    facet_grid(score ~ study, scales = "free_y") +
    scale_fill_manual(values = c(low = "#1F77B4", high = "#FF7F0E"), guide = "none") +
    labs(x = "Salt condition", y = "Score (log10 RPM; ratio log2)",
         title = "Osmotolerant / osmosensitive scores, low vs high salt",
         subtitle = "SALT-3 LSD -> HSD; BEAM placebo V2 -> V4") +
    theme_Publication()
ggsave(file.path(out_dir, "B_salt_effect_scores.pdf"), p_b, width = 7, height = 8)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — C. SCORE CHANGE VS BP AND URINARY SODIUM CHANGE
# ══════════════════════════════════════════════════════════════════════════════

healthy <- diagnosis %>% filter(diagnosis_group == "Healthy") %>% pull(participant_id)
keep_c  <- c(healthy, beam_placebo)

d_scores <- scores %>%
    select(participant_id, study, salt, all_of(nacl_score_cols)) %>%
    pivot_longer(all_of(nacl_score_cols), names_to = "score") %>%
    pivot_wider(names_from = salt, values_from = value) %>%
    mutate(delta = high - low)
delta_wide <- d_scores %>% select(participant_id, study, score, delta) %>%
    pivot_wider(names_from = score, values_from = delta)
base_wide <- d_scores %>% select(participant_id, score, low) %>%
    pivot_wider(names_from = score, values_from = low)

d_urine <- urine %>% pivot_wider(names_from = salt, values_from = urine_na) %>%
    transmute(participant_id, d_urine_na = high - low)

df_c <- delta_wide %>%
    filter(participant_id %in% keep_c) %>%
    left_join(delta_bp, by = "participant_id") %>%
    left_join(d_urine, by = "participant_id")
cat(sprintf("\nC. participants: %d (SALT-3 Healthy %d, BEAM placebo %d)\n", nrow(df_c),
            sum(df_c$study == "SALT-3"), sum(df_c$study == "BEAM")))

delta_out <- c("d_SBP", "d_DBP", "d_abpm_sys", "d_abpm_dia", "d_urine_na")
res_c <- spearman_grid(df_c, delta_out)
write.csv2(res_c, file.path(out_dir, "C_delta_spearman.csv"), row.names = FALSE)

cat("\n=== C1. Delta score vs delta BP / urinary sodium — p < 0.05 ===\n")
print(as.data.frame(res_c %>% filter(pval < 0.05) %>% arrange(subset, pval)),
      row.names = FALSE, digits = 3)

# C2. baseline score as predictor of the BP rise (script 6's model)
df_c2 <- base_wide %>%
    filter(participant_id %in% keep_c) %>%
    mutate(across(all_of(nacl_score_cols), zs)) %>%
    left_join(delta_bp, by = "participant_id") %>%
    left_join(demo, by = "participant_id") %>%
    mutate(study = factor(if_else(grepl("^BEAM", participant_id), "BEAM", "SALT-3"),
                          levels = c("SALT-3", "BEAM")))
res_c2 <- expand_grid(score = nacl_score_cols, outcome = delta_out[1:4]) %>%
    pmap_dfr(function(score, outcome) {
        d <- df_c2 %>% transmute(x = .data[[score]], y = .data[[outcome]], Age, sex, study) %>%
            drop_na()
        if (nrow(d) < 10) return(NULL)
        ct <- summary(lm(y ~ x + Age + sex + study, data = d))$coefficients
        tibble(score = score, outcome = outcome, n = nrow(d), estimate = ct["x", 1],
               se = ct["x", 2], ci_low = ct["x", 1] - 1.96 * ct["x", 2],
               ci_high = ct["x", 1] + 1.96 * ct["x", 2], pval = ct["x", 4])
    }) %>%
    mutate(qval = p.adjust(pval, "fdr"), sig = sig_mark(qval, pval))
write.csv2(res_c2, file.path(out_dir, "C_baseline_score_predicts_delta_bp.csv"), row.names = FALSE)

cat("\n=== C2. lm(delta BP ~ baseline score_z + Age + sex + study), mmHg per SD ===\n")
print(as.data.frame(res_c2 %>% filter(score %in% c("nacl_ratio", "nacl_up", "nacl_down"))),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — HEATMAP OF A AND C1
# ══════════════════════════════════════════════════════════════════════════════

heat <- bind_rows(res_a %>% mutate(analysis = "A. Baseline level"),
                  res_c %>% mutate(analysis = "C. Change with salt")) %>%
    mutate(outcome = factor(outcome_labels[outcome], levels = outcome_labels),
           score = factor(nacl_score_labels[score], levels = rev(nacl_score_labels)),
           subset = factor(subset, levels = c("SALT-3", "BEAM", "Pooled")))
lim <- max(abs(heat$rho), na.rm = TRUE)
p_h <- ggplot(heat, aes(outcome, score, fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sig), size = 3.4, vjust = 0.75) +
    facet_grid(subset ~ analysis, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2E6DA8", mid = "white", high = "#C0392B",
                         limits = c(-lim, lim), name = "Spearman rho") +
    labs(x = NULL, y = NULL,
         title = "Osmotolerant / osmosensitive scores — SALT-3 + BEAM placebo",
         subtitle = "Stars: FDR within subset and analysis; • nominal p < 0.05. Pooled: within-study z.") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(),
          panel.grid = element_blank())
ggsave(file.path(out_dir, "heatmap_nacl_scores_spearman.pdf"), p_h, width = 11, height = 9)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
