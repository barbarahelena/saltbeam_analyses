# Table 1 — SALT-3 Baseline Characteristics

library(tableone)
library(dplyr)
library(stringr)

# ── Data ──────────────────────────────────────────────────────────────────────
demo <- readRDS("data/processed_data/SALT3_long_demographics.rds")
labs <- readRDS("data/processed_data/SALT3_long_labs.rds")
bp   <- readRDS("data/processed_data/SALT3_long_bp.rds")

dir.create("results/2_trials/salt3/tables", recursive = TRUE, showWarnings = FALSE)

# ── Baseline dataset (screening visit) ───────────────────────────────────────
scr <- demo %>%
  filter(visit == "screening") %>%
  left_join(
    labs %>%
      filter(visit == "screening") %>%
      select(participant_id, eGFR, glucose, Hb, albumine, CRP,
             ur24_sodium, ur24_protein_L),
    by = "participant_id"
  ) %>%
  left_join(
    bp %>%
      filter(visit == "screening") %>%
      select(participant_id, mean_sys_bp, mean_dia_bp, mean_bpm),
    by = "participant_id"
  ) %>%
  mutate(
    egfr_group = case_when(
      eGFR >= 60 ~ "≥60 ml/min",
      eGFR <  60 ~ "<60 ml/min"
    ) %>% factor(levels = c("≥60 ml/min", "<60 ml/min"))
  )

# ── Variable lists ────────────────────────────────────────────────────────────
table1_vars <- c(
  # Demographics & anthropometrics
  "Age", "sex", "ethnicity", "bmi", "waist_hip_ratio",
  # Lifestyle & medication
  "smoking", "alcohol", "med",
  # Comorbidities
  "med_hx_hypertension", "med_hx_diabetes",
  "med_hx_mi", "med_hx_arrhythmias", "med_hx_lvh",
  # Vitals
  "mean_sys_bp", "mean_dia_bp", "mean_bpm",
  # Labs
  "eGFR", "glucose", "Hb", "albumine", "CRP",
  # 24-hour urine (screening collection)
  "ur24_sodium", "ur24_protein_L"
)

cat_vars <- c(
  "sex", "ethnicity", "smoking", "alcohol", "med",
  "med_hx_hypertension", "med_hx_diabetes",
  "med_hx_mi", "med_hx_arrhythmias", "med_hx_lvh"
)

nonnormal_vars <- c("CRP", "ur24_sodium", "ur24_protein_L")


# ── Table 1: stratified by diagnosis group ────────────────────────────────────
t1 <- scr %>%
  select(all_of(c(table1_vars, "diagnosis_group"))) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars,
    strata     = "diagnosis_group",
    test       = TRUE
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1 <- t1 %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1, "results/2_trials/salt3/tables/tableone_SALT3_by_diagnosis.csv")

# ── Table 1: stratified by eGFR group (≥60 vs <60 ml/min) ────────────────────
t1_egfr <- scr %>%
  select(all_of(c(table1_vars, "egfr_group"))) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars,
    strata     = "egfr_group",
    test       = TRUE
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1_egfr <- t1_egfr %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1_egfr, "results/2_trials/salt3/tables/tableone_SALT3_by_egfr.csv")

# ── Table 1: overall (no stratification) ─────────────────────────────────────
t1_overall <- scr %>%
  select(all_of(table1_vars)) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1_overall <- t1_overall %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1_overall, "results/2_trials/salt3/tables/tableone_SALT3_overall.csv")

message("Done. Tables written to results/2_trials/salt3/tables/")


# ══════════════════════════════════════════════════════════════════════════════
# MICROBIOME SUBSET (participants with shotgun metagenomics fecal samples)
# ══════════════════════════════════════════════════════════════════════════════

# Extract participant IDs from MetaPhlAn column names (format: S027_HSD / S027_LSD)
mb_samples <- scan(
  "data/processed_data/metaphlan_salt.txt",
  what = "", nlines = 1, quiet = TRUE
)
mb_samples <- mb_samples[mb_samples != "clade_name"]

mb_ids <- sprintf("SALT3_%03d", as.integer(str_extract(mb_samples, "\\d+"))) |>
  unique()

scr_mb <- scr %>%
  filter(participant_id %in% mb_ids) %>%
  droplevels()

cat(sprintf("\nMicrobiome subset: %d participants (Healthy=%d, CKD=%d, DKD=%d)\n",
  nrow(scr_mb),
  sum(scr_mb$diagnosis_group == "Healthy", na.rm = TRUE),
  sum(scr_mb$diagnosis_group == "CKD",     na.rm = TRUE),
  sum(scr_mb$diagnosis_group == "DKD",     na.rm = TRUE)
))

# ── Microbiome table: overall ─────────────────────────────────────────────────
t1_mb <- scr_mb %>%
  select(all_of(table1_vars)) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1_mb <- t1_mb %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1_mb, "results/2_trials/salt3/tables/tableone_SALT3_microbiome_overall.csv")

# ── Microbiome table: stratified by diagnosis group ───────────────────────────
# Note: CKD n=3 — cell sizes too small for reliable testing; test=FALSE
t1_mb_dx <- scr_mb %>%
  select(all_of(c(table1_vars, "diagnosis_group"))) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars,
    strata     = "diagnosis_group",
    test       = FALSE
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1_mb_dx <- t1_mb_dx %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1_mb_dx, "results/2_trials/salt3/tables/tableone_SALT3_microbiome_by_diagnosis.csv")

# ── Microbiome table: stratified by eGFR group ────────────────────────────────
# Note: <60 ml/min n=6 — cell sizes too small for reliable testing; test=FALSE
t1_mb_egfr <- scr_mb %>%
  select(all_of(c(table1_vars, "egfr_group"))) %>%
  CreateTableOne(
    data       = .,
    vars       = table1_vars,
    factorVars = cat_vars,
    strata     = "egfr_group",
    test       = FALSE
  ) %>%
  print(nonnormal = nonnormal_vars, missing = TRUE) %>%
  as.data.frame()

t1_mb_egfr <- t1_mb_egfr %>% mutate(across(everything(), \(x) trimws(x, "both")))
write.csv2(t1_mb_egfr, "results/2_trials/salt3/tables/tableone_SALT3_microbiome_by_egfr.csv")

message("Microbiome tables written to results/2_trials/salt3/tables/")
