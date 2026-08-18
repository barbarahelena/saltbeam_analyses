# Linear mixed models for shotgun microbiome — BEAM study (placebo group)
# Barbara Verhaar, bjh.verhaar@gmail.com
# Placebo group only: V2 (baseline) → V4 (4 weeks salt) → V5 (1 week washout)
# Model: y ~ visit + (1|participant_id), reference = V2

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(lme4)
library(lmerTest)

# ── Theme ──────────────────────────────────────────────────────────────────────
theme_Publication <- function(base_size = 14, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.8), hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.65)),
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

visit_colors <- c("V2" = "#1F77B4FF", "V4" = "#FF7F0EFF", "V5" = "#2CA02CFF")
visit_labels <- c("V2" = "Baseline", "V4" = "Treatment\n(4w)", "V5" = "Washout\n(1w)")

fmt_pq <- function(p, q) {
    if (length(p) == 0 || is.na(p)) return("NA")
    paste0("p=", formatC(p, digits = 3, format = "g"))
}

# ══════════════════════════════════════════════════════════════════════════════
# DATA
# ══════════════════════════════════════════════════════════════════════════════

demo_wide <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Sex, Age, eGFR, Treatment_group)

placebo_ids <- demo_wide$participant_id
cat(sprintf("Placebo participants: %d\n", length(placebo_ids)))

mp_raw <- read_tsv("data/processed_data/metaphlan_beam.txt", show_col_types = FALSE)

mp_species <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0)

mp_long <- mp_species %>%
    mutate(
        participant_id = str_remove(sample_id, "_V[0-9]+$"),
        visit          = str_extract(sample_id, "V[0-9]+$")
    )

df_all <- mp_long %>%
    filter(participant_id %in% placebo_ids, visit %in% c("V2", "V4", "V5")) %>%
    left_join(demo_wide, by = "participant_id") %>%
    mutate(visit = factor(visit, levels = c("V2", "V4", "V5")))

cat(sprintf("Samples: %d  |  Participants: %d\n",
            nrow(df_all), n_distinct(df_all$participant_id)))
print(table(df_all$visit))

# ── Prevalence filter ──────────────────────────────────────────────────────────
abund_thr <- 0.005
prev_thr  <- 0.15

species_cols <- setdiff(names(mp_species), "sample_id")
species_cols <- species_cols[!grepl("^s__GGB", species_cols)]

v2_df <- df_all %>% filter(visit == "V2")
v4_df <- df_all %>% filter(visit == "V4")
v5_df <- df_all %>% filter(visit == "V5")

prev_ok <- vapply(species_cols, function(sp) {
    p2 <- sum(v2_df[[sp]] > abund_thr, na.rm = TRUE) / nrow(v2_df)
    p4 <- sum(v4_df[[sp]] > abund_thr, na.rm = TRUE) / nrow(v4_df)
    p5 <- sum(v5_df[[sp]] > abund_thr, na.rm = TRUE) / nrow(v5_df)
    p2 >= prev_thr | p4 >= prev_thr | p5 >= prev_thr
}, logical(1))

species_keep <- species_cols[prev_ok]
cat(sprintf("Species after prevalence filter: %d / %d\n",
            length(species_keep), length(species_cols)))

# ── CLR-transform ──────────────────────────────────────────────────────────────
# Centered log-ratio, computed over the full composition (all species, incl.
# unclassified GGB bins) so the per-sample geometric mean reflects the true
# simplex, not just the subset of species later tested.
all_species_cols <- setdiff(names(mp_species), "sample_id")
species_mat      <- as.matrix(mp_species[, all_species_cols])

# Per-species pseudocount: half that species' own smallest observed non-zero
# value, rather than one constant shared across species of very different
# typical abundance.
clr_pseudo <- apply(species_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
clr_pseudo[is.na(clr_pseudo)] <- min(clr_pseudo, na.rm = TRUE)

clr_log_mat <- log2(sweep(species_mat, 2, clr_pseudo, "+"))
clr_mat     <- clr_log_mat - rowMeans(clr_log_mat)
colnames(clr_mat) <- all_species_cols

mp_species_clr <- bind_cols(mp_species["sample_id"], as_tibble(clr_mat))

df_clr <- df_all %>%
    select(-all_of(all_species_cols)) %>%
    left_join(mp_species_clr, by = "sample_id")

# ── Join compliance covariates ─────────────────────────────────────────────────
beam_labs <- readRDS("data/BEAM/lab_results.RDS") %>%
    rename(participant_id = ID)
df_clr <- df_clr %>% left_join(beam_labs, by = c("participant_id", "visit"))

beam_intv <- readRDS("data/BEAM/intervention.RDS") %>%
    rename(participant_id = ID) %>%
    select(participant_id, noncompliant_days = Total_NonCompliantDays)
df_clr <- df_clr %>% left_join(beam_intv, by = "participant_id")

cat(sprintf("UrineSodium available: %d / %d samples\n",
            sum(!is.na(df_clr$UrineSodium)), nrow(df_clr)))
cat(sprintf("noncompliant_days available: %d / %d samples\n",
            sum(!is.na(df_clr$noncompliant_days)), nrow(df_clr)))

# ══════════════════════════════════════════════════════════════════════════════
# MAIN LMM — y ~ visit + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

dir.create("results/microbiome/lmm_beam", recursive = TRUE, showWarnings = FALSE)

# ── Diagnostic — run these lines before the loop to verify the data ───────────
cat(sprintf("df_clr rows: %d\n", nrow(df_clr)))
cat(sprintf("species_keep: %d species\n", length(species_keep)))
cat(sprintf("visit column class: %s\n", class(df_clr$visit)))
cat(sprintf("visit values:\n")); print(table(df_clr$visit, useNA = "always"))
cat(sprintf("participant_id unique: %d\n", n_distinct(df_clr$participant_id)))

sp_test      <- species_keep[1]
df_clr$y     <- df_clr[[sp_test]]
cat(sprintf("\nTest species: %s\n", sp_test))
cat(sprintf("  y non-NA values: %d / %d\n", sum(!is.na(df_clr$y)), nrow(df_clr)))

fit_test <- tryCatch(
    lmer(y ~ visit + (1 | participant_id), data = df_clr, REML = FALSE),
    error = function(e) { cat("  lmer error:", e$message, "\n"); NULL }
)
if (!is.null(fit_test)) {
    cat("  Model converged. Coefficient table:\n")
    print(summary(fit_test)$coefficients)
} else {
    cat("  Model FAILED — check error message above\n")
}
# ─────────────────────────────────────────────────────────────────────────────

p_col <- "Pr(>|t|)"
lmm_results <- list()

for (sp in species_keep) {
    df_clr$y <- df_clr[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + (1 | participant_id), data = df_clr, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    rows <- grep("^visitV[0-9]", rownames(coef_tab))
    if (length(rows) == 0) next
    for (r in rows) {
        lmm_results[[length(lmm_results) + 1]] <- tibble(
            species  = sp,
            Tax      = gsub("_", " ", sub("s__", "", sp)),
            contrast = sub("visit", "", rownames(coef_tab)[r]),
            estimate = round(coef_tab[r, "Estimate"], 4),
            se       = round(coef_tab[r, "Std. Error"], 4),
            ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
            ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
            pval     = round(coef_tab[r, p_col], 5)
        )
    }
}

res_all <- bind_rows(lmm_results) %>%
    group_by(contrast) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(sig = case_when(
        pval < 0.001 ~ "***",
        pval < 0.01  ~ "**",
        pval < 0.05  ~ "*",
        TRUE         ~ ""
    )) %>%
    arrange(contrast, pval)

cat(sprintf("\nMain LMM done. Rows in results: %d\n", nrow(res_all)))
cat("Significant (p < 0.05) by contrast:\n")
print(res_all %>% filter(pval < 0.05) %>% count(contrast))

write.csv2(res_all, "results/microbiome/lmm_beam/lmm_results_all.csv", row.names = FALSE)
cat("Saved: lmm_results_all.csv\n")

res_v4 <- res_all %>% filter(contrast == "V4")
res_v5 <- res_all %>% filter(contrast == "V5")
write.csv2(res_v4, "results/microbiome/lmm_beam/lmm_results_V4_vs_V2.csv", row.names = FALSE)
write.csv2(res_v5, "results/microbiome/lmm_beam/lmm_results_V5_vs_V2.csv", row.names = FALSE)
cat("Saved: lmm_results_V4_vs_V2.csv, lmm_results_V5_vs_V2.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# COMPLIANCE-ADJUSTED LMM — y ~ visit + UrineSodium + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

df_urine <- df_clr %>% filter(!is.na(UrineSodium))
cat(sprintf("\nSamples for urine sodium model: %d\n", nrow(df_urine)))

lmm_urine <- list()

for (sp in species_keep) {
    df_urine$y <- df_urine[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + UrineSodium + (1 | participant_id),
                              data = df_urine, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    rows <- grep("^visitV[0-9]", rownames(coef_tab))
    if (length(rows) == 0) next
    for (r in rows) {
        lmm_urine[[length(lmm_urine) + 1]] <- tibble(
            species  = sp,
            Tax      = gsub("_", " ", sub("s__", "", sp)),
            contrast = sub("visit", "", rownames(coef_tab)[r]),
            estimate = round(coef_tab[r, "Estimate"], 4),
            se       = round(coef_tab[r, "Std. Error"], 4),
            ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
            ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
            pval     = round(coef_tab[r, p_col], 5)
        )
    }
}

res_urine <- bind_rows(lmm_urine) %>%
    group_by(contrast) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    arrange(contrast, pval)

write.csv2(res_urine, "results/microbiome/lmm_beam/lmm_results_adj_urine.csv", row.names = FALSE)
cat("Saved: lmm_results_adj_urine.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# COMPLIANCE-ADJUSTED LMM — y ~ visit + noncompliant_days + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

df_compl <- df_clr %>% filter(!is.na(noncompliant_days))
cat(sprintf("\nSamples for noncompliance model: %d\n", nrow(df_compl)))

lmm_compl <- list()

for (sp in species_keep) {
    df_compl$y <- df_compl[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + noncompliant_days + (1 | participant_id),
                              data = df_compl, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    rows <- grep("^visitV[0-9]", rownames(coef_tab))
    if (length(rows) == 0) next
    for (r in rows) {
        lmm_compl[[length(lmm_compl) + 1]] <- tibble(
            species  = sp,
            Tax      = gsub("_", " ", sub("s__", "", sp)),
            contrast = sub("visit", "", rownames(coef_tab)[r]),
            estimate = round(coef_tab[r, "Estimate"], 4),
            se       = round(coef_tab[r, "Std. Error"], 4),
            ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
            ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
            pval     = round(coef_tab[r, p_col], 5)
        )
    }
}

res_compl <- bind_rows(lmm_compl) %>%
    group_by(contrast) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    arrange(contrast, pval)

write.csv2(res_compl, "results/microbiome/lmm_beam/lmm_results_adj_noncompliance.csv", row.names = FALSE)
cat("Saved: lmm_results_adj_noncompliance.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# PLOTS
# ══════════════════════════════════════════════════════════════════════════════

make_plot_paired <- function(sp, taxname, df, res) {
    df$y <- df[[sp]]
    pv4 <- res$pval[res$species == sp & res$contrast == "V4"]
    qv4 <- res$qval[res$species == sp & res$contrast == "V4"]
    pv5 <- res$pval[res$species == sp & res$contrast == "V5"]
    qv5 <- res$qval[res$species == sp & res$contrast == "V5"]

    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(colour = "grey30", alpha = 0.8, size = 1.5) +
        scale_fill_manual(values = visit_colors) +
        scale_x_discrete(labels = visit_labels) +
        theme_Publication() +
        theme(legend.position = "none") +
        labs(x = "", y = "CLR abundance",
             title    = taxname,
             subtitle = paste0("V4 vs V2: ", fmt_pq(pv4, qv4),
                               "  |  V5 vs V2: ", fmt_pq(pv5, qv5)))
}

save_plots <- function(species_vec, filename) {
    if (length(species_vec) == 0) {
        message("  No species — skipping ", basename(filename))
        return(invisible(NULL))
    }
    plist <- lapply(species_vec, function(sp)
        make_plot_paired(sp, gsub("_", " ", sub("s__", "", sp)), df_clr, res_all))
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("  Saved %d plots — %s", n, basename(filename)))
}

v4_up   <- res_all %>% filter(contrast == "V4", pval < 0.05, estimate > 0) %>% arrange(pval) %>% pull(species)
v4_down <- res_all %>% filter(contrast == "V4", pval < 0.05, estimate < 0) %>% arrange(pval) %>% pull(species)
v5_up   <- res_all %>% filter(contrast == "V5", pval < 0.05, estimate > 0) %>% arrange(pval) %>% pull(species)
v5_down <- res_all %>% filter(contrast == "V5", pval < 0.05, estimate < 0) %>% arrange(pval) %>% pull(species)

cat(sprintf("\nV4 — increased: %d, decreased: %d\n", length(v4_up), length(v4_down)))
cat(sprintf("V5 — increased: %d, decreased: %d\n", length(v5_up), length(v5_down)))

save_plots(v4_up,   "results/microbiome/lmm_beam/lmm_plots_V4_increased.pdf")
save_plots(v4_down, "results/microbiome/lmm_beam/lmm_plots_V4_decreased.pdf")
save_plots(v5_up,   "results/microbiome/lmm_beam/lmm_plots_V5_increased.pdf")
save_plots(v5_down, "results/microbiome/lmm_beam/lmm_plots_V5_decreased.pdf")

# ══════════════════════════════════════════════════════════════════════════════
# LACTOBACILLUS TARGETED ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

lacto_cols <- grep("^s__Lactobacillus_", species_cols, value = TRUE)
lacto_cols <- lacto_cols[vapply(lacto_cols,
    function(sp) sum(df_all[[sp]] > 0, na.rm = TRUE) >= 2, logical(1))]
cat(sprintf("\nLactobacillus species with ≥2 detections: %d\n", length(lacto_cols)))

lmm_lacto <- list()
for (sp in lacto_cols) {
    df_clr$y <- df_clr[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + (1 | participant_id), data = df_clr, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    rows <- grep("^visitV[0-9]", rownames(coef_tab))
    if (length(rows) == 0) next
    for (r in rows) {
        lmm_lacto[[length(lmm_lacto) + 1]] <- tibble(
            species  = sp,
            Tax      = gsub("_", " ", sub("s__", "", sp)),
            contrast = sub("visit", "", rownames(coef_tab)[r]),
            estimate = round(coef_tab[r, "Estimate"], 4),
            se       = round(coef_tab[r, "Std. Error"], 4),
            pval     = round(coef_tab[r, p_col], 5)
        )
    }
}

res_lacto <- bind_rows(lmm_lacto)
if (nrow(res_lacto) > 0) {
    res_lacto <- res_lacto %>%
        group_by(contrast) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        arrange(contrast, pval)
}

write.csv2(res_lacto, "results/microbiome/lmm_beam/lmm_results_lactobacillus.csv", row.names = FALSE)
cat("Saved: lmm_results_lactobacillus.csv\n")

sig_lacto <- if (nrow(res_lacto) > 0) res_lacto %>% filter(pval < 0.05) %>% pull(species) %>% unique() else character(0)
if (length(sig_lacto) > 0) {
    plist_lacto <- lapply(sig_lacto, function(sp)
        make_plot_paired(sp, gsub("_", " ", sub("s__", "", sp)), df_clr, res_lacto))
    n  <- length(plist_lacto)
    nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist_lacto, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = "results/microbiome/lmm_beam/lmm_plots_lactobacillus.pdf",
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("Saved %d Lactobacillus plots", n))
} else {
    message("No significant Lactobacillus species (p < 0.05)")
}

# Total Lactobacillus trajectory
lacto_cols_all <- grep("^s__Lactobacillus_", species_cols, value = TRUE)
lacto_sum <- df_all %>%
    transmute(lacto_sum = rowSums(across(all_of(lacto_cols_all)), na.rm = TRUE)) %>%
    pull(lacto_sum)

# Pseudocount: half the smallest observed non-zero total-Lactobacillus
# abundance, rather than an arbitrary fixed constant.
lacto_pseudo <- min(lacto_sum[lacto_sum > 0]) / 2

df_lacto <- df_all %>%
    select(participant_id, visit, all_of(lacto_cols_all)) %>%
    mutate(lacto_total = log2(rowSums(across(all_of(lacto_cols_all)), na.rm = TRUE) + lacto_pseudo))

lacto_mat <- df_lacto %>%
    select(participant_id, visit, lacto_total) %>%
    pivot_wider(names_from = visit, values_from = lacto_total) %>%
    filter(!is.na(V2), !is.na(V4), !is.na(V5))

if (nrow(lacto_mat) >= 5) {
    ft <- friedman.test(as.matrix(lacto_mat[, c("V2", "V4", "V5")]))
    cat(sprintf("\nFriedman test — total Lactobacillus: p = %.4f\n", ft$p.value))
}

p_lacto_traj <- ggplot(df_lacto, aes(x = visit, y = lacto_total)) +
    geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                 width = 0.5, color = "grey30") +
    geom_line(aes(group = participant_id), color = "grey50", alpha = 0.5, linewidth = 0.4) +
    geom_point(colour = "grey30", alpha = 0.8, size = 1.8) +
    scale_fill_manual(values = visit_colors) +
    scale_x_discrete(labels = visit_labels) +
    theme_Publication() +
    theme(legend.position = "none") +
    labs(x = "", y = "Total Lactobacillus log2(% + pseudocount)",
         title = "Lactobacillus trajectory (placebo group)")

ggsave(p_lacto_traj,
       filename = "results/microbiome/lmm_beam/lactobacillus_trajectory.pdf",
       width = 5, height = 5, device = cairo_pdf)
cat("Saved: lactobacillus_trajectory.pdf\n")

message("All done.")
