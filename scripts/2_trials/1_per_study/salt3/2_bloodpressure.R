# Blood Pressure Analysis — SALT-3 Study
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl

# Libraries ----
library(tidyverse)
library(lmerTest)   # wraps lme4; adds Satterthwaite p-values to lmer()
library(ggpubr)
library(ggsci)
library(rstatix)    # pairwise fisher tests with tidy output
library(Cairo)      # unicode-safe device for Δ / ≥ symbols in PDF and PNG

# Functions ----

theme_Publication <- function(base_size = 12, base_family = "sans") {
  library(grid)
  library(ggthemes)
  (theme_foundation(base_size = base_size, base_family = base_family)
    + theme(
      plot.title        = element_text(face = "bold", size = rel(1.0), hjust = 0.5),
      text              = element_text(),
      panel.background  = element_rect(colour = NA, fill = NA),
      plot.background   = element_rect(colour = NA, fill = NA),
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

# Run unadjusted and adjusted LMM; return model objects + anova tables.
# data must already be filtered to HSD/LSD visits only.
linearmixed_bp <- function(data, var) {
  data1 <- data %>%
    mutate(
      y    = {{ var }},
      diet = factor(visit, levels = c("LSD", "HSD"))  # LSD = reference
    )

  model0 <- lmer(y ~ diet * egfr_group + (1 | participant_id), data = data1)
  anova0 <- anova(model0)

  model1 <- lmer(
    y ~ diet * egfr_group + Age + sex + bmi + (1 | participant_id),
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
  p_diet <- lmm_res$anova1["diet",                  "Pr(>F)"]
  p_int  <- lmm_res$anova1["diet:egfr_group", "Pr(>F)"]
  paste0(
    "Diet: p=", fmt_p(p_diet),
    "   |   Diet×Group: p=", fmt_p(p_int),
    "   (adjusted for age, sex, BMI)"
  )
}

plot_bp_boxplot <- function(data, var, lmm_res, ylab, title) {
  data1 <- data %>%
    mutate(
      y    = {{ var }},
      diet = factor(visit, levels = c("LSD", "HSD"),
                    labels = c("Low Salt", "High Salt"))
    ) %>%
    filter(!is.na(y))

  colors <- pal_d3()(2)

  ggplot(data1, aes(x = diet, y = y, fill = diet)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.55) +
    geom_jitter(width = 0.12, size = 0.9, alpha = 0.45, colour = "grey30") +
    facet_wrap(~egfr_group) +
    scale_fill_manual(values = colors) +
    labs(x = "", y = ylab, title = title, subtitle = pval_subtitle(lmm_res)) +
    theme_Publication() +
    theme(
      legend.position = "none",
      plot.subtitle   = element_text(size = rel(0.72), hjust = 0.5,
                                     face = "italic", colour = "grey30")
    )
}

plot_bp_lines <- function(data, var, ylab, title) {
  data1 <- data %>%
    mutate(
      y     = {{ var }},
      visit = factor(visit,
                     levels = c("screening", "LSD", "HSD"),
                     labels = c("Screening", "Low Salt", "High Salt"))
    ) %>%
    filter(!is.na(y))

  summ <- data1 %>%
    group_by(egfr_group, visit) %>%
    summarise(
      mean_y = mean(y, na.rm = TRUE),
      se_y   = sd(y, na.rm = TRUE) / sqrt(sum(!is.na(y))),
      .groups = "drop"
    )

  colors <- c("≥60 ml/min" = "#1F77B4FF", "<60 ml/min" = "#FF7F0EFF")

  ggplot() +
    geom_line(data = data1,
              mapping = aes(x = visit, y = y, group = participant_id),
              colour = "grey75", alpha = 0.45, linewidth = 0.3) +
    geom_line(data = summ,
              mapping = aes(x = visit, y = mean_y,
                            group = egfr_group, colour = egfr_group),
              linewidth = 1.3) +
    geom_errorbar(data = summ,
                  mapping = aes(x = visit, ymin = mean_y - se_y, ymax = mean_y + se_y,
                                colour = egfr_group),
                  width = 0.12, linewidth = 0.9) +
    geom_point(data = summ,
               mapping = aes(x = visit, y = mean_y, colour = egfr_group),
               size = 3) +
    facet_wrap(~egfr_group) +
    scale_colour_manual(values = colors) +
    labs(x = "", y = ylab, title = title) +
    theme_Publication() +
    theme(legend.position = "none",
          axis.text.x     = element_text(angle = 25, hjust = 1))
}

# Returns a save function bound to a specific subfolder.
make_saver <- function(subdir) {
  function(plot, name, width = 9, height = 5) {
    path <- str_c("results/2_trials/salt3/bloodpressure/", subdir, "/")
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    ggsave(str_c(path, name, ".pdf"),  plot = plot, width = width, height = height,
           device = cairo_pdf)
    ggsave(str_c(path, name, ".svg"),  plot = plot, width = width, height = height,
           device = CairoSVG)
    ggsave(str_c(path, name, ".png"),  plot = plot, width = width, height = height,
           dpi = 300, device = CairoPNG)
  }
}

# ── Analysis function ──────────────────────────────────────────────────────────
# df_bp     : HSD/LSD rows with baseline covariates joined
# df_bp_all : all visits (including screening) with baseline covariates joined
# subdir    : subfolder under results/2_trials/salt3/bloodpressure/
run_bp_analysis <- function(df_bp, df_bp_all, subdir) {

  save_plot  <- make_saver(subdir)
  outdir     <- str_c("results/2_trials/salt3/bloodpressure/", subdir)
  colors_grp <- c("≥60 ml/min" = "#1F77B4FF", "<60 ml/min" = "#FF7F0EFF")

  # Office BP — LMM ----
  sys_res  <- df_bp %>% linearmixed_bp(mean_sys_bp)
  dia_res  <- df_bp %>% linearmixed_bp(mean_dia_bp)
  map_res  <- df_bp %>% linearmixed_bp(MAP)
  bpm_res  <- df_bp %>% linearmixed_bp(mean_bpm)
  pwv_res  <- df_bp %>% linearmixed_bp(PWV)

  # ABPM — LMM ----
  abpm_24h_sys_res   <- df_bp %>% linearmixed_bp(mean_24h_sys_ABPM)
  abpm_24h_dia_res   <- df_bp %>% linearmixed_bp(mean_24h_dia_ABPM)
  abpm_24h_bpm_res   <- df_bp %>% linearmixed_bp(mean_24h_bpm_ABPM)
  abpm_day_sys_res   <- df_bp %>% linearmixed_bp(mean_day_sys_ABPM)
  abpm_day_dia_res   <- df_bp %>% linearmixed_bp(mean_day_dia_ABPM)
  abpm_night_sys_res <- df_bp %>% linearmixed_bp(mean_night_sys_ABPM)
  abpm_night_dia_res <- df_bp %>% linearmixed_bp(mean_night_dia_ABPM)

  # Summary of all LMM p-values ----
  lmm_summary <- tibble(
    outcome = c(
      "Office systolic BP", "Office diastolic BP", "MAP", "Heart rate", "PWV",
      "ABPM 24h systolic", "ABPM 24h diastolic", "ABPM 24h HR",
      "ABPM daytime systolic", "ABPM daytime diastolic",
      "ABPM nighttime systolic", "ABPM nighttime diastolic"
    ),
    lmm = list(
      sys_res, dia_res, map_res, bpm_res, pwv_res,
      abpm_24h_sys_res, abpm_24h_dia_res, abpm_24h_bpm_res,
      abpm_day_sys_res, abpm_day_dia_res,
      abpm_night_sys_res, abpm_night_dia_res
    )
  ) %>%
    mutate(
      p_diet_unadj = map_dbl(lmm, ~ .x$anova0["diet", "Pr(>F)"]),
      p_int_unadj  = map_dbl(lmm, ~ .x$anova0["diet:egfr_group", "Pr(>F)"]),
      p_diet_adj   = map_dbl(lmm, ~ .x$anova1["diet", "Pr(>F)"]),
      p_int_adj    = map_dbl(lmm, ~ .x$anova1["diet:egfr_group", "Pr(>F)"])
    ) %>%
    select(-lmm)
  print(lmm_summary)
  write.csv2(lmm_summary, str_c(outdir, "/lmm_pvalues_summary.csv"), row.names = FALSE)

  # Office BP — Boxplots ----
  (p_sys_box <- plot_bp_boxplot(df_bp, mean_sys_bp, sys_res,
                                 "Systolic BP (mmHg)", "Office Systolic Blood Pressure"))
  save_plot(p_sys_box, "officebp_sys_boxplot")

  (p_dia_box <- plot_bp_boxplot(df_bp, mean_dia_bp, dia_res,
                                 "Diastolic BP (mmHg)", "Office Diastolic Blood Pressure"))
  save_plot(p_dia_box, "officebp_dia_boxplot")

  (p_map_box <- plot_bp_boxplot(df_bp, MAP, map_res,
                                 "MAP (mmHg)", "Mean Arterial Pressure"))
  save_plot(p_map_box, "officebp_map_boxplot")

  (p_pwv_box <- plot_bp_boxplot(df_bp, PWV, pwv_res,
                                 "PWV (m/s)", "Pulse Wave Velocity"))
  save_plot(p_pwv_box, "officebp_pwv_boxplot")

  # Office BP — Line plots ----
  (p_sys_line <- plot_bp_lines(df_bp_all, mean_sys_bp,
                                "Systolic BP (mmHg)", "Office Systolic Blood Pressure"))
  save_plot(p_sys_line, "officebp_sys_lines")

  (p_dia_line <- plot_bp_lines(df_bp_all, mean_dia_bp,
                                "Diastolic BP (mmHg)", "Office Diastolic Blood Pressure"))
  save_plot(p_dia_line, "officebp_dia_lines")

  (p_map_line <- plot_bp_lines(df_bp_all, MAP,
                                "MAP (mmHg)", "Mean Arterial Pressure"))
  save_plot(p_map_line, "officebp_map_lines")

  (p_pwv_line <- plot_bp_lines(df_bp_all, PWV,
                                "PWV (m/s)", "Pulse Wave Velocity"))
  save_plot(p_pwv_line, "officebp_pwv_lines")

  # ABPM — Boxplots ----
  (p_abpm_24h_sys_box <- plot_bp_boxplot(df_bp, mean_24h_sys_ABPM, abpm_24h_sys_res,
                                          "24h Systolic BP (mmHg)", "ABPM 24h Systolic"))
  save_plot(p_abpm_24h_sys_box, "abpm_24h_sys_boxplot")

  (p_abpm_24h_dia_box <- plot_bp_boxplot(df_bp, mean_24h_dia_ABPM, abpm_24h_dia_res,
                                          "24h Diastolic BP (mmHg)", "ABPM 24h Diastolic"))
  save_plot(p_abpm_24h_dia_box, "abpm_24h_dia_boxplot")

  (p_abpm_day_sys_box <- plot_bp_boxplot(df_bp, mean_day_sys_ABPM, abpm_day_sys_res,
                                          "Daytime Systolic BP (mmHg)", "ABPM Daytime Systolic"))
  save_plot(p_abpm_day_sys_box, "abpm_day_sys_boxplot")

  (p_abpm_day_dia_box <- plot_bp_boxplot(df_bp, mean_day_dia_ABPM, abpm_day_dia_res,
                                          "Daytime Diastolic BP (mmHg)", "ABPM Daytime Diastolic"))
  save_plot(p_abpm_day_dia_box, "abpm_day_dia_boxplot")

  (p_abpm_night_sys_box <- plot_bp_boxplot(df_bp, mean_night_sys_ABPM, abpm_night_sys_res,
                                            "Nighttime Systolic BP (mmHg)", "ABPM Nighttime Systolic"))
  save_plot(p_abpm_night_sys_box, "abpm_night_sys_boxplot")

  (p_abpm_night_dia_box <- plot_bp_boxplot(df_bp, mean_night_dia_ABPM, abpm_night_dia_res,
                                            "Nighttime Diastolic BP (mmHg)", "ABPM Nighttime Diastolic"))
  save_plot(p_abpm_night_dia_box, "abpm_night_dia_boxplot")

  # ABPM — Line plots ----
  (p_abpm_24h_sys_line <- plot_bp_lines(df_bp_all, mean_24h_sys_ABPM,
                                         "24h Systolic BP (mmHg)", "ABPM 24h Systolic"))
  save_plot(p_abpm_24h_sys_line, "abpm_24h_sys_lines")

  (p_abpm_24h_dia_line <- plot_bp_lines(df_bp_all, mean_24h_dia_ABPM,
                                         "24h Diastolic BP (mmHg)", "ABPM 24h Diastolic"))
  save_plot(p_abpm_24h_dia_line, "abpm_24h_dia_lines")

  (p_abpm_day_sys_line <- plot_bp_lines(df_bp_all, mean_day_sys_ABPM,
                                         "Daytime Systolic BP (mmHg)", "ABPM Daytime Systolic"))
  save_plot(p_abpm_day_sys_line, "abpm_day_sys_lines")

  (p_abpm_night_sys_line <- plot_bp_lines(df_bp_all, mean_night_sys_ABPM,
                                           "Nighttime Systolic BP (mmHg)", "ABPM Nighttime Systolic"))
  save_plot(p_abpm_night_sys_line, "abpm_night_sys_lines")

  message("LMM and main plots done for: ", subdir)

  # ── Salt sensitivity: delta analyses ────────────────────────────────────────

  # Delta (HSD - LSD) per participant — office BP
  # df_bp already has egfr_group via baseline_cov join.
  deltas <- df_bp %>%
    select(participant_id, visit, egfr_group, mean_sys_bp, mean_dia_bp, MAP) %>%
    pivot_wider(names_from = visit,
                values_from = c(mean_sys_bp, mean_dia_bp, MAP)) %>%
    filter(!is.na(mean_sys_bp_HSD), !is.na(mean_sys_bp_LSD),
           !is.na(mean_dia_bp_HSD), !is.na(mean_dia_bp_LSD),
           !is.na(MAP_HSD),          !is.na(MAP_LSD)) %>%
    mutate(
      delta_sys = mean_sys_bp_HSD - mean_sys_bp_LSD,
      delta_dia = mean_dia_bp_HSD - mean_dia_bp_LSD,
      delta_map = MAP_HSD          - MAP_LSD,
      salt_sensitive = factor(
        ifelse(delta_map >= 8, "Salt-sensitive", "Salt-resistant"),
        levels = c("Salt-resistant", "Salt-sensitive")
      )
    ) %>%
    droplevels()

  delta_summary <- deltas %>%
    group_by(egfr_group) %>%
    summarise(
      n        = n(),
      sys_mean = round(mean(delta_sys, na.rm = TRUE), 1),
      sys_sd   = round(sd(delta_sys,   na.rm = TRUE), 1),
      dia_mean = round(mean(delta_dia, na.rm = TRUE), 1),
      dia_sd   = round(sd(delta_dia,   na.rm = TRUE), 1),
      map_mean = round(mean(delta_map, na.rm = TRUE), 1),
      map_sd   = round(sd(delta_map,   na.rm = TRUE), 1),
      .groups  = "drop"
    )
  print(delta_summary)
  write.csv2(delta_summary, str_c(outdir, "/delta_summary.csv"), row.names = FALSE)

  ss_props <- deltas %>%
    group_by(egfr_group) %>%
    summarise(n = n(), n_ss = sum(salt_sensitive == "Salt-sensitive"), .groups = "drop") %>%
    mutate(pct = n_ss / n)
  print(ss_props)

  ss_tab      <- table(deltas$egfr_group, deltas$salt_sensitive)
  ss_pairwise <- pairwise_fisher_test(ss_tab, p.adjust.method = "BH")
  cat("\n=== Chi-square (overall) ===\n"); print(chisq.test(ss_tab))
  print(ss_pairwise)
  write.csv2(ss_props, str_c(outdir, "/salt_sensitivity_proportions.csv"), row.names = FALSE)

  # Plot 1: Delta distributions (sys, dia, MAP) ----
  deltas_long <- deltas %>%
    select(participant_id, egfr_group, salt_sensitive,
           delta_sys, delta_dia, delta_map) %>%
    pivot_longer(cols = c(delta_sys, delta_dia, delta_map),
                 names_to = "outcome", values_to = "delta") %>%
    mutate(outcome = factor(outcome,
                            levels = c("delta_sys", "delta_dia", "delta_map"),
                            labels = c("Systolic BP", "Diastolic BP", "MAP")))

  map_threshold <- data.frame(
    outcome = factor("MAP", levels = c("Systolic BP", "Diastolic BP", "MAP")),
    yint    = 8
  )

  (p_delta <- ggplot(deltas_long,
                     aes(x = egfr_group, y = delta, fill = egfr_group)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.5) +
    geom_hline(data = map_threshold, aes(yintercept = yint),
               colour = "#BC3C29", linetype = "dashed", linewidth = 0.7) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
    geom_jitter(aes(colour = egfr_group), width = 0.12, size = 1.2, alpha = 0.6) +
    facet_wrap(~outcome) +
    scale_fill_manual(values  = colors_grp) +
    scale_colour_manual(values = colors_grp) +
    labs(x = "", y = "Δ BP HSD − LSD (mmHg)",
         title    = "Office BP change: High Salt vs Low Salt",
         subtitle = "Dashed red line = 8 mmHg MAP threshold for salt sensitivity") +
    theme_Publication() +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = rel(0.72), hjust = 0.5,
                                         face = "italic", colour = "grey30")))
  save_plot(p_delta, "delta_distributions", width = 10, height = 5)

  # Plot 2: Salt sensitivity proportions ----
  (p_ss_prop <- ggplot(ss_props, aes(x = egfr_group, y = pct * 100,
                                      fill = egfr_group)) +
    geom_col(width = 0.55, alpha = 0.8, colour = "black", linewidth = 0.4) +
    geom_text(aes(y = pct * 100, label = paste0(n_ss, "/", n)),
              nudge_x = 0.26, hjust = 0, vjust = 0.4, size = 3.2, colour = "grey30") +
    scale_fill_manual(values = colors_grp) +
    scale_y_continuous(limits = c(0, 85), breaks = seq(0, 80, 20),
                       labels = function(x) paste0(x, "%")) +
    labs(x = "", y = "Salt-sensitive (%)",
         title    = "Prevalence of Salt Sensitivity by Group",
         subtitle = paste0("Salt sensitivity: ΔMAP ≥ 8 mmHg (HSD vs LSD) | ",
                           "Overall chi-square p=", fmt_p(chisq.test(ss_tab)$p.value))) +
    theme_Publication() +
    theme(legend.position = "none",
          plot.subtitle   = element_text(size = rel(0.72), hjust = 0.5,
                                         face = "italic", colour = "grey30")))
  save_plot(p_ss_prop, "salt_sensitivity_proportions", width = 6, height = 5)

  # Plot 3: Individual MAP deltas by salt sensitivity status ----
  (p_ss_indiv <- ggplot(deltas,
                         aes(x = egfr_group, y = delta_map,
                             colour = salt_sensitive, shape = salt_sensitive)) +
    geom_hline(yintercept = 0,  colour = "grey60", linewidth = 0.5) +
    geom_hline(yintercept = 8, colour = "#BC3C29", linetype = "dashed", linewidth = 0.7) +
    geom_jitter(width = 0.18, size = 2.5, alpha = 0.8) +
    scale_colour_manual(values = c("Salt-resistant" = "grey50",
                                    "Salt-sensitive" = "#BC3C29"), name = NULL) +
    scale_shape_manual(values  = c("Salt-resistant" = 16, "Salt-sensitive" = 17),
                       name = NULL) +
    labs(x = "", y = "Δ MAP HSD − LSD (mmHg)",
         title    = "Individual MAP Change by Group",
         subtitle = "Red dashed line = 8 mmHg threshold | triangles = salt-sensitive") +
    theme_Publication() +
    theme(legend.position = "bottom",
          plot.subtitle   = element_text(size = rel(0.72), hjust = 0.5,
                                         face = "italic", colour = "grey30")))
  save_plot(p_ss_indiv, "salt_sensitivity_individual_map", width = 6, height = 5)

  # Plot 4: ABPM deltas ----
  abpm_vars <- c("mean_24h_sys_ABPM", "mean_24h_dia_ABPM",
                 "mean_day_sys_ABPM", "mean_day_dia_ABPM",
                 "mean_night_sys_ABPM", "mean_night_dia_ABPM")

  deltas_abpm <- df_bp %>%
    select(participant_id, visit, egfr_group, all_of(abpm_vars)) %>%
    pivot_wider(names_from = visit, values_from = all_of(abpm_vars)) %>%
    filter(if_all(everything(), ~ !is.na(.x))) %>%
    mutate(
      delta_24h_sys   = mean_24h_sys_ABPM_HSD   - mean_24h_sys_ABPM_LSD,
      delta_24h_dia   = mean_24h_dia_ABPM_HSD   - mean_24h_dia_ABPM_LSD,
      delta_day_sys   = mean_day_sys_ABPM_HSD   - mean_day_sys_ABPM_LSD,
      delta_day_dia   = mean_day_dia_ABPM_HSD   - mean_day_dia_ABPM_LSD,
      delta_night_sys = mean_night_sys_ABPM_HSD - mean_night_sys_ABPM_LSD,
      delta_night_dia = mean_night_dia_ABPM_HSD - mean_night_dia_ABPM_LSD
    ) %>%
    droplevels()

  deltas_abpm_long <- deltas_abpm %>%
    select(participant_id, egfr_group, starts_with("delta_")) %>%
    pivot_longer(cols = starts_with("delta_"), names_to = "outcome", values_to = "delta") %>%
    mutate(outcome = factor(outcome,
                            levels = c("delta_24h_sys", "delta_24h_dia",
                                       "delta_day_sys", "delta_day_dia",
                                       "delta_night_sys", "delta_night_dia"),
                            labels = c("24h Systolic", "24h Diastolic",
                                       "Daytime Systolic", "Daytime Diastolic",
                                       "Nighttime Systolic", "Nighttime Diastolic")))

  (p_delta_abpm <- ggplot(deltas_abpm_long,
                           aes(x = egfr_group, y = delta, fill = egfr_group)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.5) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
    geom_jitter(aes(colour = egfr_group), width = 0.12, size = 1.2, alpha = 0.6) +
    facet_wrap(~outcome, ncol = 2) +
    scale_fill_manual(values  = colors_grp) +
    scale_colour_manual(values = colors_grp) +
    labs(x = "", y = "Δ ABPM HSD − LSD (mmHg)",
         title = "ABPM change: High Salt vs Low Salt") +
    theme_Publication() +
    theme(legend.position = "none"))
  save_plot(p_delta_abpm, "delta_abpm", width = 6, height = 10)

  message("Salt sensitivity analyses complete for: ", subdir)
}

# ── Data ───────────────────────────────────────────────────────────────────────
demo <- readRDS("data/processed_data/SALT3_long_demographics.rds")
bp   <- readRDS("data/processed_data/SALT3_long_bp.rds")

# Screening eGFR — fixed baseline kidney-function group per participant
egfr_baseline <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
  filter(visit == "screening") %>%
  select(participant_id, eGFR)

baseline_cov <- demo %>%
  filter(visit == "screening") %>%
  left_join(egfr_baseline, by = "participant_id") %>%
  mutate(
    egfr_group = case_when(
      eGFR >= 60 ~ "≥60 ml/min",
      eGFR <  60 ~ "<60 ml/min"
    ) %>% factor(levels = c("≥60 ml/min", "<60 ml/min"))
  ) %>%
  select(participant_id, Age, sex, bmi, egfr_group)

df_bp <- bp %>%
  filter(visit %in% c("HSD", "LSD")) %>%
  left_join(baseline_cov, by = "participant_id")

df_bp_all <- bp %>%
  left_join(baseline_cov, by = "participant_id")

# ── Run 1: all participants ────────────────────────────────────────────────────
run_bp_analysis(df_bp, df_bp_all, subdir = "all_participants")

# ── Run 2: participants with microbiome data only ──────────────────────────────
mb_sample_ids  <- read_tsv("data/processed_data/metaphlan_salt.txt",
                            show_col_types = FALSE) %>% names() %>% .[-1]
mb_participant_ids <- demo %>%
  filter(sample_id %in% mb_sample_ids) %>%
  distinct(participant_id) %>%
  pull(participant_id)

df_bp_mb     <- df_bp     %>% filter(participant_id %in% mb_participant_ids) %>% droplevels()
df_bp_all_mb <- df_bp_all %>% filter(participant_id %in% mb_participant_ids) %>% droplevels()

run_bp_analysis(df_bp_mb, df_bp_all_mb, subdir = "microbiome_participants")
