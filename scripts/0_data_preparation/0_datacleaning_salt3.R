## Clean SALT3 data

library(tidyverse)
library(readxl)

# ── Derived variable functions ────────────────────────────────────────────────
# CKD-EPI 2021 eGFR; creatinine in µmol/L, sex as factor "Male"/"Female"
calc_egfr <- function(creatinine_umol, age, sex) {
  is_female <- sex == "Female"
  kappa     <- ifelse(is_female, 0.7, 0.9)
  alpha     <- ifelse(is_female, -0.241, -0.302)
  sex_mult  <- ifelse(is_female, 1.012, 1)
  scr_mgdl  <- creatinine_umol / 88.4
  142 *
    pmin(scr_mgdl / kappa, 1)^alpha *
    pmax(scr_mgdl / kappa, 1)^-1.200 *
    0.9938^age * sex_mult
}

# ── Directories ───────────────────────────────────────────────────────────────
data_dir    <- "data/SALT"
results_dir <- "data/processed_data"
dir.create(results_dir, showWarnings = FALSE)


# ── Read raw data ─────────────────────────────────────────────────────────────
# dec = "." because data uses dot decimals despite semicolon separation
df_raw <- read.csv2(
  file.path(data_dir, "SALT-3_export_20250912.csv"),
  dec        = ".",
  na.strings = c("", "NA"),
  check.names = FALSE
)


# ── Drop redundant #No columns (each is the mirror of its #Yes counterpart) ───
df_raw <- df_raw %>%
  select(-`HS_day3#No`, -`HS_day5#No`, -`ls_day3#No`, -`ls_day5#No`)


# ── Fix naming inconsistencies ─────────────────────────────────────────────────
# Format: old_name = "new_name" (flipped when applied via setNames below)
rename_map <- c(
  # Day urine collection: remove # syntax, use lowercase visit prefix
  "HS_day3#Yes"                                          = "hs_day3_collected",
  "HS_day5#Yes"                                          = "hs_day5_collected",
  "ls_day3#Yes"                                          = "ls_day3_collected",
  "ls_day5#Yes"                                          = "ls_day5_collected",
  # LSD visit: trailing _1 are data-entry artefacts
  "ls_ur24_creatinine_1"                                 = "ls_ur24_creatinine",
  "ls_ur24_urea_1"                                       = "ls_ur24_urea",
  "ls_ur24_chloride_1"                                   = "ls_ur24_chloride",
  "ls_ur24_glucose_1"                                    = "ls_ur24_glucose",
  "ls_temp_1"                                            = "ls_temp",
  # Inconsistent 24ur prefix → ur24
  "scr_24ur_chloride_L"                                  = "scr_ur24_chloride_L",
  "hs_24ur_chloride_L"                                   = "hs_ur24_chloride_L",
  "ls_24ur_chloride_L"                                   = "ls_ur24_chloride_L",
  # Standardise temperature name across visits
  "phys_temperature"                                     = "phys_temp",
  # Screening visit date: clarify it refers to the screening visit
  "dem_date_visit"                                       = "screening_date",
  # Medical history: remove # and spaces
  "dem_medical_history#Hypertension"                     = "med_hx_hypertension",
  "dem_medical_history#Diabetes"                         = "med_hx_diabetes",
  "dem_medical_history#Malignancy"                       = "med_hx_malignancy",
  "dem_medical_history#Myocardial infarction"            = "med_hx_mi",
  "dem_medical_history#Arrhythmias"                      = "med_hx_arrhythmias",
  "dem_medical_history#Left ventricular hypertrophy"     = "med_hx_lvh",
  "dem_medical_history#Cerebral infarction"              = "med_hx_stroke",
  "dem_medical_history#Brain hemorrhage"                 = "med_hx_brain_hemorrhage",
  "dem_medical_history#Aneurysm of the aorta"            = "med_hx_aortic_aneurysm",
  "dem_medical_history#Retinal disorders"                = "med_hx_retinal_disorders",
  "dem_medical_history#Glaucoma"                         = "med_hx_glaucoma",
  "dem_medical_history#Eye surgery for other conditions" = "med_hx_eye_surgery",
  "dem_medical_history#None of the above"                = "med_hx_none",
  "Diagnosis"                                            = "diagnosis_group",
  # Admin column names: remove spaces
  "Randomization Id"                                     = "randomization_id",
  "Randomization Group"                                  = "randomization_group",
  "Randomized On"                                        = "randomized_on"
)

# rename_map is written as old = new; setNames flips to new = "old" for dplyr
df_raw <- df_raw %>% rename(!!!setNames(names(rename_map), rename_map))


# ── Participant & sample IDs ───────────────────────────────────────────────────
df_raw <- df_raw %>%
  mutate(
    participant_id = sprintf("SALT3_%03d", as.integer(`Participant Id`)),
    sample_id_hsd  = sprintf("S%03d_HSD",   as.integer(`Participant Id`)),
    sample_id_lsd  = sprintf("S%03d_LSD",   as.integer(`Participant Id`))
  )

# ── Exclude screen-only dropouts (no HSD or LSD visit data) ──────────────────
df_raw <- df_raw %>%
  filter(!participant_id %in% c("SALT3_024", "SALT3_213"))


# ── Clinical recodes ───────────────────────────────────────────────────────────
df_raw <- df_raw %>%
  mutate(
    randomization_group = recode(randomization_group,
                                 "Hoog zout" = "HSD_first",
                                 "Laag zout" = "LSD_first"),
    # Source: 1 = Male, 0 = Female → 1 = Male, 2 = Female
    dem_sex = factor(
      case_when(dem_sex == 1 ~ 1L, dem_sex == 0 ~ 2L, TRUE ~ NA_integer_),
      levels = c(1, 2), labels = c("Male", "Female")
    ),
    diagnosis_group = factor(
      diagnosis_group,
      levels = c(0, 1, 2), labels = c("Healthy", "CKD", "DKD")
    )
  )


# ── Derived: ethnicity ─────────────────────────────────────────────────────────
# dem_ethnicity == 0 → European Dutch; the 7 non-Dutch participants have text
# in dem_spec_ethnicity. Both source columns are dropped after this step.
df_raw <- df_raw %>%
  mutate(
    ethnicity = case_when(
      dem_ethnicity == 0         ~ "European Dutch",
      !is.na(dem_spec_ethnicity) ~ str_to_title(dem_spec_ethnicity),
      TRUE                       ~ NA_character_
    )
  )


# ── Replace -99 / -95 missing-value codes with NA ─────────────────────────────
df_raw <- df_raw %>%
  mutate(across(where(is.numeric), ~ ifelse(.x %in% c(-99, -95), NA_real_, .x)))


# ── Binary recoding ────────────────────────────────────────────────────────────
df_raw <- df_raw %>%
  mutate(INCL_confirm = factor(
    ifelse(INCL_confirm == "Yes", 1L, ifelse(INCL_confirm == "No", 0L, NA_integer_)),
    levels = c(0, 1), labels = c("No", "Yes")
  ))

binary_vars <- c(
  # Inclusion (INCL01, INCL02 dropped below — constant 0)
  "INCL03",
  # Demographics
  "dem_pregnancy_test_performed",
  "dem_smoking", "dem_alcohol",
  # Medical history (aortic_aneurysm and retinal_disorders dropped — constant 0)
  "med_hx_hypertension", "med_hx_diabetes", "med_hx_malignancy", "med_hx_mi",
  "med_hx_arrhythmias", "med_hx_lvh", "med_hx_stroke", "med_hx_brain_hemorrhage",
  "med_hx_glaucoma", "med_hx_eye_surgery", "med_hx_none",
  "dem_ckd", "dem_med",
  # Screening physical
  "phys_cor", "phys_peri_edema",
  # HSD visit (hs_FinAp_performed, hs_BIA_performed, hs_ABPM_performed dropped — constant 0)
  "hs_day3_collected", "hs_day5_collected",
  "hs_peri_edema", "hs_PWV_performed",
  "hs_cytocam_performed", "hs_retinal_imaging_performed",
  "hs_skin_biopsy_performed", "hs_cytocam_nitroglycerin_performed",
  "hs_FinAp_nitroglycerin_performed",
  # LSD visit (ls_FinAp_performed, ls_ABPM_performed, ls_BIA_performed dropped — constant 0)
  "ls_day3_collected", "ls_day5_collected",
  "ls_peri_edema", "ls_PWV_performed",
  "ls_cytocam_performed", "ls_retinal_imaging_performed",
  "ls_skin_biopsy_performed", "ls_cytocam_nitroglycerin_performed",
  "ls_FinAp_nitroglycerin_performed"
)
binary_vars <- intersect(binary_vars, names(df_raw))

df_raw <- df_raw %>%
  mutate(across(all_of(binary_vars),
                ~ factor(.x, levels = c(0, 1), labels = c("No", "Yes"))))


# ── Drop uninformative columns ────────────────────────────────────────────────
drop_vars <- c(
  # Constant (no variance across participants)
  "Site Abbreviation",           # all AMC
  "INCL01", "INCL02",            # all 0 — all participants passed these criteria
  "dem_pregnancy",               # all 1 for females, NA for males — no information
  "dem_pregnancy_test_result",   # all 1 among those tested — no information
  "dem_drugs_quantity",          # constant 0
  "med_hx_aortic_aneurysm",      # no participant has this condition
  "med_hx_retinal_disorders",    # no participant has this condition
  # Performed flags that are constant 0 despite data existing (recording error)
  "hs_FinAp_performed", "hs_BIA_performed", "hs_ABPM_performed",
  "ls_FinAp_performed", "ls_ABPM_performed", "ls_BIA_performed",
  # Administrative — not clinically relevant
  "Participant Status",          # removed after filtering dropouts above
  "Participant Creation Date",
  "phys_report_abn_exam",        # 94% NA, free-text field
  # Ethnicity source columns — replaced by derived `ethnicity`
  "dem_ethnicity", "dem_spec_ethnicity",
  # Urine fraction storage logistics — not clinical measurements
  "hs_urf_creat", "hs_urf_storage",
  "hs_urf_storage_microvials_centrifuged", "hs_urf_storage_microvials_raw",
  "hs_urf_storage_centrifuged_large",
  "ls_urf_creat", "ls_urf_storage",
  "ls_urf_storage_microvials_centrifuged", "ls_urf_storage_microvials_raw",
  "ls_urf_storage_centrifuged_large"
)

df_clean <- df_raw %>%
  select(-any_of(drop_vars)) %>%
  rename_with(~ str_remove(.x, "^dem_"), starts_with("dem_"))


# ══════════════════════════════════════════════════════════════════════════════
# FECES COLLECTION METADATA
# ══════════════════════════════════════════════════════════════════════════════
# NOTE ON DATE QUALITY: some cells in this spreadsheet contain 5-digit numeric
# strings (e.g. "45516") that do not correspond to any standard date format when
# cross-referenced against the known visit dates in the main dataset. These are
# data-entry errors and are set to NA. Only DD/MM/YYYY text dates are parsed.
# Bristol stool scores are reliable throughout.

feces_raw <- read_excel(
  file.path(data_dir, "Overzicht Fecesverzameling SALT-3.xlsx"),
  col_types = "text"
)

feces_wide <- feces_raw %>%
  filter(is.na(note) | note != "dropout") %>%
  mutate(
    participant_id    = sprintf("SALT3_%03d", as.integer(ID)),
    lsd_feces_date    = suppressWarnings(dmy(LSD.fecesdate, quiet = TRUE)),
    hsd_feces_date    = suppressWarnings(dmy(HSD.fecesdate, quiet = TRUE)),
    lsd_feces_bristol = as.integer(LSD.bristol),
    hsd_feces_bristol = as.integer(HSD.bristol)
  ) %>%
  select(participant_id, lsd_feces_date, lsd_feces_bristol,
         hsd_feces_date, hsd_feces_bristol)

# Long version for joining to df_long (one row per participant × visit)
feces_long <- feces_wide %>%
  pivot_longer(
    cols          = -participant_id,
    names_to      = c("visit", ".value"),
    names_pattern = "^(lsd|hsd)_feces_(.*)"
  ) %>%
  mutate(visit = toupper(visit)) %>%
  rename(feces_date = date, feces_bristol = bristol)


# ══════════════════════════════════════════════════════════════════════════════
# WIDE FORMAT
# ══════════════════════════════════════════════════════════════════════════════

df_wide <- df_clean %>%
  select(participant_id, sample_id_hsd, sample_id_lsd,
         everything(), -`Participant Id`) %>%
  left_join(feces_wide, by = "participant_id") %>%
  mutate(
    lsd_feces_days_before_visit = as.integer(dmy(ls_date_visit) - lsd_feces_date),
    hsd_feces_days_before_visit = as.integer(dmy(hs_date_visit) - hsd_feces_date),
    eGFR_scr = calc_egfr(scr_creatinine, Age, sex),
    eGFR_hsd = calc_egfr(hs_creatinine,  Age, sex),
    eGFR_lsd = calc_egfr(ls_creatinine,  Age, sex)
  )

saveRDS(df_wide, file.path(results_dir, "SALT3_wide.rds"))
write.csv(df_wide, file.path(results_dir, "SALT3_wide.csv"), row.names = FALSE, na = "")


# ══════════════════════════════════════════════════════════════════════════════
# LONG FORMAT
# ══════════════════════════════════════════════════════════════════════════════

# Columns present at all visits (demographics + admin, replicated per row)
baseline_vars <- c(
  "randomization_id", "randomization_group", "randomized_on",
  "infconsdate", "INCL03", "INCL_confirm", "diagnosis_group",
  "screening_date", "Age", "ethnicity",
  # Former dem_ variables (prefix removed)
  "sex", "pregnancy_test_performed", "smoking", "smoke_quantity",
  "alcohol", "alcohol_quantity", "drugs", "ckd", "ckd_diagnosis", "med",
  names(df_clean)[startsWith(names(df_clean), "med_hx_")]
)
baseline_vars <- intersect(baseline_vars, names(df_clean))

# File-upload reference columns — informative in wide, removed from long
upload_pattern <- "FinAp_upload|FinAp_IDX|FinAp_XML|NTG_IDX|NTG_XML|nitroglycerin_upload|nitroglycerin_IDX|nitroglycerin_XML"
upload_cols <- names(df_clean)[str_detect(names(df_clean), upload_pattern)]

# ── Screening visit ───────────────────────────────────────────────────────────
scr_cols <- setdiff(
  names(df_clean)[startsWith(names(df_clean), "scr_") |
                    startsWith(names(df_clean), "phys_")],
  upload_cols
)

df_scr <- df_clean %>%
  select(participant_id, all_of(baseline_vars), all_of(scr_cols)) %>%
  rename_with(~ str_remove(.x, "^scr_"),  starts_with("scr_")) %>%
  rename_with(~ str_remove(.x, "^phys_"), starts_with("phys_")) %>%
  mutate(visit = "screening", sample_id = NA_character_)

# ── HSD visit ─────────────────────────────────────────────────────────────────
hs_cols <- setdiff(names(df_clean)[startsWith(names(df_clean), "hs_")], upload_cols)

df_hsd <- df_clean %>%
  select(participant_id, all_of(baseline_vars), all_of(hs_cols), sample_id_hsd) %>%
  rename_with(~ str_remove(.x, "^hs_"), starts_with("hs_")) %>%
  rename(sample_id = sample_id_hsd) %>%
  mutate(visit = "HSD")

# ── LSD visit ─────────────────────────────────────────────────────────────────
ls_cols <- setdiff(names(df_clean)[startsWith(names(df_clean), "ls_")], upload_cols)

df_lsd <- df_clean %>%
  select(participant_id, all_of(baseline_vars), all_of(ls_cols), sample_id_lsd) %>%
  rename_with(~ str_remove(.x, "^ls_"), starts_with("ls_")) %>%
  rename(sample_id = sample_id_lsd) %>%
  mutate(visit = "LSD")

# ── Combine ───────────────────────────────────────────────────────────────────
df_long <- bind_rows(df_scr, df_hsd, df_lsd) %>%
  mutate(date_visit = coalesce(date_visit, screening_date)) %>%
  left_join(feces_long, by = c("participant_id", "visit")) %>%
  mutate(
    feces_days_before_visit = as.integer(dmy(date_visit) - feces_date),
    eGFR = calc_egfr(creatinine, Age, sex)
  ) %>%
  select(participant_id, sample_id, visit, everything()) %>%
  arrange(participant_id, match(visit, c("screening", "HSD", "LSD")))

saveRDS(df_long, file.path(results_dir, "SALT3_long.rds"))
write.csv(df_long, file.path(results_dir, "SALT3_long.csv"), row.names = FALSE, na = "")


# ══════════════════════════════════════════════════════════════════════════════
# THEMATIC LONG SPLITS
# ══════════════════════════════════════════════════════════════════════════════

id_vars <- c("participant_id", "sample_id", "visit")

# ── Demographics ──────────────────────────────────────────────────────────────
demo_cols <- c(
  "randomization_id", "randomization_group", "randomized_on",
  "infconsdate", "INCL03", "INCL_confirm", "diagnosis_group",
  "screening_date", "date_visit", "Age", "ethnicity",
  # Former dem_ variables (prefix removed)
  "sex", "pregnancy_test_performed", "smoking", "smoke_quantity",
  "alcohol", "alcohol_quantity", "drugs", "ckd", "ckd_diagnosis", "med",
  names(df_long)[startsWith(names(df_long), "med_hx_")],
  # Anthropometrics & visit vitals
  "height", "weight", "bmi", "waist", "hip", "waist_hip_ratio",
  "peri_edema", "ankle_left", "ankle_right", "temp", "days_diet", "cor"
)

df_long_demographics <- df_long %>%
  select(all_of(id_vars), any_of(demo_cols))

saveRDS(df_long_demographics, file.path(results_dir, "SALT3_long_demographics.rds"))

# ── Blood pressure ────────────────────────────────────────────────────────────
# Note: ABPM_performed dropped (constant 0 with a single recording error)
bp_cols <- c(
  # Office BP (3 readings + means)
  "dia_bp_1", "dia_bp_2", "dia_bp_3", "sys_bp_1", "sys_bp_2", "sys_bp_3",
  "mean_dia_bp", "mean_sys_bp", "MAP",
  "bpm_1", "bpm_2", "bpm_3", "mean_bpm",
  "breathing_1", "breathing_2", "breathing_3", "mean_breathing",
  # PWV
  "PWV_performed", "PWV", "PWV_sd", "PWV_moment",
  # ABPM
  "ABPM_h", "ABPM_min", "ABPM_readings",
  "mean_24h_sys_ABPM", "mean_24h_dia_ABPM", "mean_24h_ap_ABPM",
  "mean_24h_bpm_ABPM", "24h_PWV",
  "mean_day_sys_ABPM", "mean_day_dia_ABPM", "mean_day_ap_ABPM",
  "mean_day_bpm_ABPM", "day_PWV",
  "mean_night_sys_ABPM", "mean_night_dia_ABPM", "mean_night_ap_ABPM",
  "mean_night_bpm_ABPM", "night_PWV"
)

df_long_bp <- df_long %>%
  select(all_of(id_vars), any_of(bp_cols))

saveRDS(df_long_bp, file.path(results_dir, "SALT3_long_bp.rds"))

# ── Labs ──────────────────────────────────────────────────────────────────────
# Note: BIA_performed dropped (constant 0 — recording error); data still present
labs_cols <- c(
  # Serum chemistry & haematology (eGFR derived from creatinine via CKD-EPI 2021)
  "eGFR", "glucose", "creatinine", "urea", "natrium", "potassium", "chloride",
  "osmolality", "CRP", "HCO3", "Hb", "Ht", "mcv", "thrombo", "Leucocytes",
  "albumine", "ALAT", "AK",
  "neutrophilic_granulocytes", "lymphocytes", "eosinophilic_granulocytes",
  "basophilic_granulocytes", "monocytes", "IG",
  # 24-hour urine
  "ur24_volume", "ur24_start", "ur24_stop",
  "ur24_totalprotein", "ur24_protein_L",
  "ur24_totalmicroalbumin", "ur24_microalbumin_L",
  "ur24_creatinine", "ur24_creatinine_L",
  "ur24_urea", "ur24_urea_L",
  "ur24_sodium", "ur24_sodium_L",
  "ur24_potassium", "ur24_potassium_L",
  "ur24_chloride", "ur24_chloride_L",
  "ur24_glucose", "ur24_glucose_L",
  # Spot urine at day 3 and day 5 (HSD and LSD visits only)
  "day3_collected", "day3_urine_volume", "day3_urine_sodium", "day3_sodium_L",
  "day3_urine_creat", "day3_creat_L", "day3_urine_K", "day3_K_L",
  "day5_collected", "day5_urine_volume", "day5_urine_sodium", "day5_sodium_L",
  "day5_urine_creat", "day5_creat_L", "day5_urine_K", "day5_K_L",
  # Body composition — BIA_performed was constant 0 (not a reliable flag)
  "overhydratation", "total_body_water",
  "extracellular_water", "intracellular_water", "bcmquality",
  # Other HSD/LSD procedures
  "cytocam_performed", "retinal_imaging_performed", "skin_biopsy_performed",
  "cytocam_nitroglycerin_performed", "FinAp_nitroglycerin_performed",
  # Feces sample metadata (subset of participants; NA where date not parseable)
  "feces_date", "feces_bristol", "feces_days_before_visit"
)

df_long_labs <- df_long %>%
  select(all_of(id_vars), any_of(labs_cols))

saveRDS(df_long_labs, file.path(results_dir, "SALT3_long_labs.rds"))


# ── Summary ───────────────────────────────────────────────────────────────────
message(sprintf(
  "Done.\n  Wide:              %d rows x %d cols\n  Long (full):       %d rows x %d cols\n  Long demographics: %d rows x %d cols\n  Long BP:           %d rows x %d cols\n  Long labs:         %d rows x %d cols\nSaved to: %s",
  nrow(df_wide), ncol(df_wide),
  nrow(df_long), ncol(df_long),
  nrow(df_long_demographics), ncol(df_long_demographics),
  nrow(df_long_bp), ncol(df_long_bp),
  nrow(df_long_labs), ncol(df_long_labs),
  results_dir
))
