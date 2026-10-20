# Table 1 — BEAM Study Baseline Characteristics
# Barbara Verhaar, bjh.verhaar@gmail.com
# Demographics at V1 (pre-study screening), stratified by treatment group

library(tableone)
library(tidyverse)

dir.create("results/2_trials/beam/tables", recursive = TRUE, showWarnings = FALSE)

# ── Load demographics ──────────────────────────────────────────────────────────
# Wide-format file: one row per participant. V1 variables = pre-study measurements.
demo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(!is.na(Treatment_group)) %>%
    mutate(
        BMI     = V1_Weight / (V1_Height / 100)^2,
        Treatment_group = factor(Treatment_group, levels = c("Placebo", "Butyrate"))
    ) %>%
    rename(
        participant_id = ID,
        sys_bp         = V1_Systolic,
        dia_bp         = V1_Diastolic,
        pulse          = V1_Pulse,
        weight         = V1_Weight,
        height         = V1_Height
    )

cat(sprintf("Total N: %d  |  Placebo: %d  |  Butyrate: %d\n",
            nrow(demo),
            sum(demo$Treatment_group == "Placebo"),
            sum(demo$Treatment_group == "Butyrate")))

# ── Variable lists ─────────────────────────────────────────────────────────────
table1_vars <- c(
    "Age", "Sex", "BMI",
    "Smoking", "PackYears", "AlcoholUse",
    "BPlowMed", "HT_years",
    "eGFR",
    "sys_bp", "dia_bp", "pulse"
)

cat_vars <- c("Sex", "Smoking", "AlcoholUse", "BPlowMed")

nonnormal_vars <- c("PackYears", "HT_years")

# ── Table 1: overall (no stratification) ─────────────────────────────────────
t1_overall <- demo %>%
    select(all_of(table1_vars)) %>%
    CreateTableOne(
        data       = .,
        vars       = table1_vars,
        factorVars = cat_vars
    ) %>%
    print(nonnormal = nonnormal_vars, missing = TRUE) %>%
    as.data.frame() %>%
    mutate(across(everything(), \(x) trimws(x, "both")))

write.csv2(t1_overall, "results/2_trials/beam/tables/tableone_BEAM_overall.csv")
cat("Overall table written.\n")

# ── Table 1: stratified by treatment group ─────────────────────────────────────
t1_strat <- demo %>%
    select(all_of(c(table1_vars, "Treatment_group"))) %>%
    CreateTableOne(
        data       = .,
        vars       = table1_vars,
        factorVars = cat_vars,
        strata     = "Treatment_group",
        test       = TRUE
    ) %>%
    print(nonnormal = nonnormal_vars, missing = TRUE) %>%
    as.data.frame() %>%
    mutate(across(everything(), \(x) trimws(x, "both")))

write.csv2(t1_strat, "results/2_trials/beam/tables/tableone_BEAM_by_treatment.csv")
cat("Stratified table written.\n")


# ══════════════════════════════════════════════════════════════════════════════
# MICROBIOME SUBSET — participants with shotgun metagenomics samples (any visit)
# ══════════════════════════════════════════════════════════════════════════════

# Extract participant IDs from MetaPhlAn column headers (BEAM_018_V2 → BEAM_018)
mb_header <- scan("data/processed_data/metaphlan_beam.txt",
                  what = "", nlines = 1, quiet = TRUE)
mb_header <- mb_header[mb_header != "clade_name"]
mb_ids    <- unique(str_remove(mb_header, "_V[0-9]+$"))

cat(sprintf("\nParticipants with metagenomics data: %d\n", length(mb_ids)))

demo_mb <- demo %>%
    filter(participant_id %in% mb_ids) %>%
    droplevels()

cat(sprintf("Microbiome subset N: %d  |  Placebo: %d  |  Butyrate: %d\n",
            nrow(demo_mb),
            sum(demo_mb$Treatment_group == "Placebo"),
            sum(demo_mb$Treatment_group == "Butyrate")))

# Microbiome subset — overall
t1_mb <- demo_mb %>%
    select(all_of(table1_vars)) %>%
    CreateTableOne(
        data       = .,
        vars       = table1_vars,
        factorVars = cat_vars
    ) %>%
    print(nonnormal = nonnormal_vars, missing = TRUE) %>%
    as.data.frame() %>%
    mutate(across(everything(), \(x) trimws(x, "both")))

write.csv2(t1_mb, "results/2_trials/beam/tables/tableone_BEAM_microbiome_overall.csv")

# Microbiome subset — stratified by treatment group
t1_mb_strat <- demo_mb %>%
    select(all_of(c(table1_vars, "Treatment_group"))) %>%
    CreateTableOne(
        data       = .,
        vars       = table1_vars,
        factorVars = cat_vars,
        strata     = "Treatment_group",
        test       = FALSE   # small n per group
    ) %>%
    print(nonnormal = nonnormal_vars, missing = TRUE) %>%
    as.data.frame() %>%
    mutate(across(everything(), \(x) trimws(x, "both")))

write.csv2(t1_mb_strat, "results/2_trials/beam/tables/tableone_BEAM_microbiome_by_treatment.csv")

message("Done. Tables written to results/2_trials/beam/tables/")
