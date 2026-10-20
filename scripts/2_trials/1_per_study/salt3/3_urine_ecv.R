# Urine, ECV, and Body Composition Analysis — SALT-3 Study
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl
#
# Covers variables:
#   - Extracellular volume (ECV) — BIA-derived extracellular water
#   - Total body water, overhydration, body weight
#   - 24h urinary sodium (diet compliance)
#   - 24h urinary protein / eGFR (renal function)
#

# Libraries ----
library(tidyverse)
library(lmerTest)
library(ggpubr)
library(ggsci)

# Functions ----

theme_Publication <- function(base_size = 12, base_family = "sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size = base_size, base_family = base_family)
    + theme(
      plot.title        = element_text(face = "bold", size = rel(1.0), hjust = 0.5),
      text              = element_text(),
      panel.background  = element_rect(colour = NA),
      plot.background   = element_rect(colour = NA),
      panel.border      = element_rect(colour = NA),
      axis.title        = element_text(face = "bold", size = rel(0.8)),
      axis.title.y      = element_text(angle = 90, vjust = 2),
      axis.line.y       = element_line(colour = "black"),
      axis.title.x      = element_text(vjust = -0.2),
      axis.text         = element_text(),
      axis.line.x       = element_line(colour = "black"),
      axis.ticks.x      = element_line(),
      axis.ticks.y      = element_line(),
      panel.grid.major  = element_line(colour = "#f0f0f0"),
      panel.grid.minor  = element_blank(),
      legend.key        = element_rect(colour = NA),
      legend.position   = "right",
      legend.key.size   = unit(0.2, "cm"),
      legend.spacing    = unit(0, "cm"),
      plot.margin       = unit(c(5, 5, 5, 5), "mm"),
      strip.background  = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
      strip.text        = element_text(face = "bold"),
      plot.caption      = element_text(face = "italic", size = rel(0.6))
    ))
}

linearmixed <- function(data, var) {
  data1 <- data %>%
    mutate(
      y    = {{ var }},
      diet = factor(visit, levels = c("LSD", "HSD"))  # LSD = reference
    )

  model0 <- lmer(y ~ diet * diagnosis_group + (1 | participant_id), data = data1)
  anova0 <- anova(model0)

  model1 <- lmer(
    y ~ diet * diagnosis_group + Age + sex + bmi + (1 | participant_id),
    data = data1
  )
  anova1 <- anova(model1)

  list(model0 = model0, model1 = model1, anova0 = anova0, anova1 = anova1)
}

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  format(round(p, 3), nsmall = 3)
}

pval_subtitle <- function(lmm_res) {
  p_diet <- lmm_res$anova1["diet",                 "Pr(>F)"]
  p_int  <- lmm_res$anova1["diet:diagnosis_group", "Pr(>F)"]
  paste0(
    "Diet: p=", fmt_p(p_diet),
    "   |   Diet×Group: p=", fmt_p(p_int),
    "   (adjusted for age, sex, BMI)"
  )
}

plot_boxplot <- function(data, var, lmm_res, ylab, title) {
  data1 <- data %>%
    mutate(
      y    = {{ var }},
      diet = factor(visit, levels = c("LSD", "HSD"),
                    labels = c("Low Salt", "High Salt"))
    ) %>%
    filter(!is.na(y))

  colors <- pal_lancet()(2)

  ggplot(data1, aes(x = diet, y = y, fill = diet)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.55) +
    geom_jitter(width = 0.12, size = 0.9, alpha = 0.45, colour = "grey30") +
    facet_wrap(~diagnosis_group) +
    scale_fill_manual(values = colors) +
    labs(
      x        = "",
      y        = ylab,
      title    = title,
      subtitle = pval_subtitle(lmm_res)
    ) +
    theme_Publication() +
    theme(
      legend.position = "none",
      plot.subtitle   = element_text(size = rel(0.72), hjust = 0.5,
                                     face = "italic", colour = "grey30")
    )
}

plot_lines <- function(data, var, ylab, title) {
  data1 <- data %>%
    mutate(
      y     = {{ var }},
      visit = factor(visit,
                     levels = c("screening", "LSD", "HSD"),
                     labels = c("Screening", "Low Salt", "High Salt"))
    ) %>%
    filter(!is.na(y))

  summ <- data1 %>%
    group_by(diagnosis_group, visit) %>%
    summarise(
      mean_y = mean(y, na.rm = TRUE),
      se_y   = sd(y, na.rm = TRUE) / sqrt(sum(!is.na(y))),
      .groups = "drop"
    )

  colors <- pal_lancet()(3)

  ggplot() +
    geom_line(
      data    = data1,
      mapping = aes(x = visit, y = y, group = participant_id),
      colour  = "grey75", alpha = 0.45, linewidth = 0.3
    ) +
    geom_line(
      data    = summ,
      mapping = aes(x = visit, y = mean_y,
                    group = diagnosis_group, colour = diagnosis_group),
      linewidth = 1.3
    ) +
    geom_errorbar(
      data    = summ,
      mapping = aes(x = visit, ymin = mean_y - se_y, ymax = mean_y + se_y,
                    colour = diagnosis_group),
      width = 0.12, linewidth = 0.9
    ) +
    geom_point(
      data    = summ,
      mapping = aes(x = visit, y = mean_y, colour = diagnosis_group),
      size = 3
    ) +
    facet_wrap(~diagnosis_group) +
    scale_colour_manual(values = colors) +
    labs(x = "", y = ylab, title = title) +
    theme_Publication() +
    theme(
      legend.position = "none",
      axis.text.x     = element_text(angle = 25, hjust = 1)
    )
}

save_plot <- function(plot, name, width = 9, height = 5) {
  dir.create("results/2_trials/salt3/urine_ecv", recursive = TRUE, showWarnings = FALSE)
  ggsave(plot = plot, filename = str_c("results/2_trials/salt3/urine_ecv/", name, ".pdf"),
         width = width, height = height)
  ggsave(plot = plot, filename = str_c("results/2_trials/salt3/urine_ecv/", name, ".svg"),
         width = width, height = height)
  ggsave(plot = plot, filename = str_c("results/2_trials/salt3/urine_ecv/", name, ".png"),
         width = width, height = height, dpi = 300)
}

# Data ----
# SALT3_long contains all domains merged: demographics, labs, BP, BIA
long <- readRDS("data/processed_data/SALT3_long.rds")

# Screening-level covariates carried forward for adjusted models
baseline_cov <- long %>%
  filter(visit == "screening") %>%
  select(participant_id, Age, sex, bmi, diagnosis_group)

# Diet visits only — for LMM and boxplots
df <- long %>%
  filter(visit %in% c("HSD", "LSD")) %>%
  select(participant_id, visit, diagnosis_group,
         extracellular_water, total_body_water, overhydratation, intracellular_water,
         weight,
         ur24_sodium, ur24_sodium_L, ur24_volume,
         ur24_protein_L, ur24_microalbumin_L,
         eGFR) %>%
  left_join(baseline_cov, by = c("participant_id", "diagnosis_group"))

# All visits including screening — for line plots
df_all <- long %>%
  select(participant_id, visit,
         extracellular_water, total_body_water, overhydratation, intracellular_water,
         weight,
         ur24_sodium, ur24_sodium_L, ur24_volume,
         ur24_protein_L, ur24_microalbumin_L,
         eGFR) %>%
  left_join(baseline_cov, by = "participant_id")

# ECV / BIA — LMM ----
ecv_res      <- df %>% linearmixed(extracellular_water)
tbw_res      <- df %>% linearmixed(total_body_water)
oh_res       <- df %>% linearmixed(overhydratation)
icw_res      <- df %>% linearmixed(intracellular_water)
weight_res   <- df %>% linearmixed(weight)

# Urine — LMM ----
# ur24_sodium: primary diet compliance variable
# ur24_protein_L: proteinuria (typically right-skewed; log-transform)
ur_na_res    <- df %>% linearmixed(ur24_sodium)
ur_vol_res   <- df %>% linearmixed(ur24_volume)
prot_res     <- df %>% mutate(log_prot = log(ur24_protein_L + 0.001)) %>%
                  linearmixed(log_prot)

# Renal function — LMM ----
egfr_res     <- df %>% linearmixed(eGFR)

# Summary table ----
lmm_summary <- tibble(
  outcome = c(
    "Extracellular water (ECV)", "Total body water", "Overhydration", "Intracellular water",
    "Body weight",
    "24h urine sodium", "24h urine volume",
    "log(24h urinary protein)", "eGFR"
  ),
  lmm = list(
    ecv_res, tbw_res, oh_res, icw_res, weight_res,
    ur_na_res, ur_vol_res, prot_res, egfr_res
  )
) %>%
  mutate(
    p_diet_unadj = map_dbl(lmm, ~ .x$anova0["diet", "Pr(>F)"]),
    p_int_unadj  = map_dbl(lmm, ~ .x$anova0["diet:diagnosis_group", "Pr(>F)"]),
    p_diet_adj   = map_dbl(lmm, ~ .x$anova1["diet", "Pr(>F)"]),
    p_int_adj    = map_dbl(lmm, ~ .x$anova1["diet:diagnosis_group", "Pr(>F)"])
  ) %>%
  select(-lmm)

dir.create("results/2_trials/salt3/urine_ecv", recursive = TRUE, showWarnings = FALSE)
write.csv2(lmm_summary, "results/2_trials/salt3/urine_ecv/lmm_pvalues_summary.csv", row.names = FALSE)
print(lmm_summary)

# ECV / BIA — Boxplots ----
(p_ecv_box <- plot_boxplot(df, extracellular_water, ecv_res,
                            "Extracellular water (L)", "Extracellular Volume (ECV)"))
save_plot(p_ecv_box, "ecv_boxplot")

(p_tbw_box <- plot_boxplot(df, total_body_water, tbw_res,
                            "Total body water (L)", "Total Body Water"))
save_plot(p_tbw_box, "tbw_boxplot")

(p_oh_box <- plot_boxplot(df, overhydratation, oh_res,
                           "Overhydration (L)", "Overhydration"))
save_plot(p_oh_box, "overhydration_boxplot")

(p_weight_box <- plot_boxplot(df, weight, weight_res,
                               "Weight (kg)", "Body Weight"))
save_plot(p_weight_box, "weight_boxplot")

# Urine — Boxplots ----
(p_na_box <- plot_boxplot(df, ur24_sodium, ur_na_res,
                           "24h urinary sodium (mmol/day)", "24h Urinary Sodium — Diet Compliance"))
save_plot(p_na_box, "urine_sodium_boxplot")

(p_vol_box <- plot_boxplot(df, ur24_volume, ur_vol_res,
                            "24h urine volume (L)", "24h Urine Volume"))
save_plot(p_vol_box, "urine_volume_boxplot")

(p_prot_box <- plot_boxplot(
  df %>% mutate(log_prot = log(ur24_protein_L + 0.001)),
  log_prot, prot_res,
  "log(24h urinary protein, g/day)", "Proteinuria (log-transformed)"
))
save_plot(p_prot_box, "proteinuria_boxplot")

# Renal function — Boxplot ----
(p_egfr_box <- plot_boxplot(df, eGFR, egfr_res,
                             "eGFR (ml/min/1.73m²)", "Estimated GFR"))
save_plot(p_egfr_box, "egfr_boxplot")

# ECV / BIA — Line plots ----
(p_ecv_line <- plot_lines(df_all, extracellular_water,
                           "Extracellular water (L)", "Extracellular Volume (ECV)"))
save_plot(p_ecv_line, "ecv_lines")

(p_tbw_line <- plot_lines(df_all, total_body_water,
                           "Total body water (L)", "Total Body Water"))
save_plot(p_tbw_line, "tbw_lines")

(p_oh_line <- plot_lines(df_all, overhydratation,
                          "Overhydration (L)", "Overhydration"))
save_plot(p_oh_line, "overhydration_lines")

(p_weight_line <- plot_lines(df_all, weight,
                              "Weight (kg)", "Body Weight"))
save_plot(p_weight_line, "weight_lines")

# Urine — Line plots ----
(p_na_line <- plot_lines(df_all, ur24_sodium,
                          "24h urinary sodium (mmol/day)", "24h Urinary Sodium — Diet Compliance"))
save_plot(p_na_line, "urine_sodium_lines")

(p_prot_line <- plot_lines(
  df_all %>% mutate(log_prot = log(ur24_protein_L + 0.001)),
  log_prot,
  "log(24h urinary protein, g/day)", "Proteinuria (log-transformed)"
))
save_plot(p_prot_line, "proteinuria_lines")

(p_egfr_line <- plot_lines(df_all, eGFR,
                            "eGFR (ml/min/1.73m²)", "Estimated GFR"))
save_plot(p_egfr_line, "egfr_lines")

message("Done. Plots and summary table saved to results/2_trials/salt3/urine_ecv/")
