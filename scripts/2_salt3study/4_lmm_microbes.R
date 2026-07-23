# Linear mixed models for shotgun microbiome — SALT-3
# Barbara Verhaar, bjh.verhaar@gmail.com
# Tests change in species abundance from LSD to HSD
# Three analyses: (1) all participants, (2) Healthy only, (3) CKD/DKD (CKD + DKD pooled)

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
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.7)),
            text             = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background  = element_rect(colour = NA),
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

# ── Demographics ───────────────────────────────────────────────────────────────
demo <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit %in% c("HSD", "LSD"), !is.na(sample_id)) %>%
    mutate(
        diagnosis_group2 = case_when(
            diagnosis_group == "Healthy"          ~ "Healthy",
            diagnosis_group %in% c("CKD", "DKD") ~ "CKD/DKD"
        ) %>% factor(levels = c("Healthy", "CKD/DKD")),
        visit = factor(visit, levels = c("LSD", "HSD"))
    )

# ── MetaPhlAn — species level ──────────────────────────────────────────────────
mp_raw <- read_tsv("data/processed_data/metaphlan_salt.txt", show_col_types = FALSE)

mp_species <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0)

# ── Join and restrict to paired samples ───────────────────────────────────────
df_all <- demo %>%
    inner_join(mp_species, by = "sample_id") %>%
    group_by(participant_id) %>%
    filter(n_distinct(visit) == 2) %>%
    ungroup()

cat(sprintf("Participants with paired HSD/LSD microbiome samples: %d\n",
            n_distinct(df_all$participant_id)))
print(table(unique(df_all[, c("participant_id", "diagnosis_group2")])$diagnosis_group2))

# ── Prevalence filter ──────────────────────────────────────────────────────────
abund_thr <- 0.05
prev_thr  <- 0.25

species_cols <- setdiff(names(mp_species), "sample_id")
species_cols <- species_cols[!grepl("^s__GGB", species_cols)]

lsd_all <- df_all %>% filter(visit == "LSD")
hsd_all <- df_all %>% filter(visit == "HSD")
lsd_h   <- df_all %>% filter(visit == "LSD", diagnosis_group2 == "Healthy")
hsd_h   <- df_all %>% filter(visit == "HSD", diagnosis_group2 == "Healthy")
lsd_c   <- df_all %>% filter(visit == "LSD", diagnosis_group2 == "CKD/DKD")
hsd_c   <- df_all %>% filter(visit == "HSD", diagnosis_group2 == "CKD/DKD")

prev_ok <- function(df1, df2, sp) {
    p1 <- sum(df1[[sp]] > abund_thr, na.rm = TRUE) / nrow(df1)
    p2 <- sum(df2[[sp]] > abund_thr, na.rm = TRUE) / nrow(df2)
    p1 >= prev_thr | p2 >= prev_thr
}

pass_all     <- vapply(species_cols, function(sp) prev_ok(lsd_all, hsd_all, sp), logical(1))
pass_healthy <- vapply(species_cols, function(sp) prev_ok(lsd_h,   hsd_h,   sp), logical(1))
pass_ckd     <- vapply(species_cols, function(sp) prev_ok(lsd_c,   hsd_c,   sp), logical(1))

species_keep          <- species_cols[pass_all]
species_keep_subgroup <- species_cols[pass_healthy & pass_ckd]

cat(sprintf("\nSpecies — all: %d | subgroup: %d\n",
            length(species_keep), length(species_keep_subgroup)))

# ── CLR-transform ──────────────────────────────────────────────────────────────
# Centered log-ratio, computed over the full composition (all species, incl.
# unclassified GGB bins) so the per-sample geometric mean reflects the true
# simplex, not just the subset of species later tested.
clr_pseudo       <- 0.01
all_species_cols <- setdiff(names(mp_species), "sample_id")

clr_log_mat <- log2(as.matrix(mp_species[, all_species_cols]) + clr_pseudo)
clr_mat     <- clr_log_mat - rowMeans(clr_log_mat)
colnames(clr_mat) <- all_species_cols

mp_species_clr <- bind_cols(mp_species["sample_id"], as_tibble(clr_mat))

df_clr <- df_all %>%
    select(-all_of(all_species_cols)) %>%
    left_join(mp_species_clr, by = "sample_id")

# ── Join compliance covariates ─────────────────────────────────────────────────
labs <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit %in% c("HSD", "LSD")) %>%
    select(sample_id, ur24_sodium, feces_bristol)

df_clr <- df_clr %>% left_join(labs, by = "sample_id")

cat(sprintf("Urine sodium available: %d / %d\n",
            sum(!is.na(df_clr$ur24_sodium)), nrow(df_clr)))
cat(sprintf("Bristol stool scale available: %d / %d\n",
            sum(!is.na(df_clr$feces_bristol)), nrow(df_clr)))

dir.create("results/microbiome/lmm", recursive = TRUE, showWarnings = FALSE)

p_col <- "Pr(>|t|)"

# ══════════════════════════════════════════════════════════════════════════════
# LMM — ALL PARTICIPANTS
# Model: y ~ visit + ur24_sodium + feces_bristol + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LMM — all participants...\n")
lmm_all <- list()

for (sp in species_keep) {
    df_clr$y <- df_clr[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + ur24_sodium + feces_bristol + (1 | participant_id),
                              data = df_clr, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    r <- grep("^visitHSD$", rownames(coef_tab))
    if (length(r) == 0) next
    lmm_all[[length(lmm_all) + 1]] <- tibble(
        species  = sp,
        Tax      = gsub("_", " ", sub("s__", "", sp)),
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

res_all <- bind_rows(lmm_all) %>%
    mutate(qval = p.adjust(pval, method = "fdr"),
           sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                            pval < 0.05 ~ "*", TRUE ~ "")) %>%
    arrange(pval)

write.csv2(res_all, "results/microbiome/lmm/lmm_results_all.csv", row.names = FALSE)
cat(sprintf("Saved lmm_results_all.csv — %d species, %d significant (p<0.05)\n",
            nrow(res_all), sum(res_all$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# LMM — HEALTHY ONLY
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LMM — Healthy only...\n")
df_healthy <- df_clr %>% filter(diagnosis_group2 == "Healthy")
lmm_healthy <- list()

for (sp in species_keep_subgroup) {
    df_healthy$y <- df_healthy[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + ur24_sodium + feces_bristol + (1 | participant_id),
                              data = df_healthy, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    r <- grep("^visitHSD$", rownames(coef_tab))
    if (length(r) == 0) next
    lmm_healthy[[length(lmm_healthy) + 1]] <- tibble(
        species  = sp,
        Tax      = gsub("_", " ", sub("s__", "", sp)),
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

res_healthy <- bind_rows(lmm_healthy) %>%
    mutate(qval = p.adjust(pval, method = "fdr"),
           sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                            pval < 0.05 ~ "*", TRUE ~ "")) %>%
    arrange(pval)

write.csv2(res_healthy, "results/microbiome/lmm/lmm_results_healthy.csv", row.names = FALSE)
cat(sprintf("Saved lmm_results_healthy.csv — %d species, %d significant\n",
            nrow(res_healthy), sum(res_healthy$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# LMM — CKD/DKD ONLY
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LMM — CKD/DKD only...\n")
df_ckd <- df_clr %>% filter(diagnosis_group2 == "CKD/DKD")
lmm_ckd <- list()

for (sp in species_keep_subgroup) {
    df_ckd$y <- df_ckd[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + ur24_sodium + feces_bristol + (1 | participant_id),
                              data = df_ckd, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    r <- grep("^visitHSD$", rownames(coef_tab))
    if (length(r) == 0) next
    lmm_ckd[[length(lmm_ckd) + 1]] <- tibble(
        species  = sp,
        Tax      = gsub("_", " ", sub("s__", "", sp)),
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

res_ckd <- bind_rows(lmm_ckd) %>%
    mutate(qval = p.adjust(pval, method = "fdr"),
           sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                            pval < 0.05 ~ "*", TRUE ~ "")) %>%
    arrange(pval)

write.csv2(res_ckd, "results/microbiome/lmm/lmm_results_ckd.csv", row.names = FALSE)
cat(sprintf("Saved lmm_results_ckd.csv — %d species, %d significant\n",
            nrow(res_ckd), sum(res_ckd$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# PLOTS
# ══════════════════════════════════════════════════════════════════════════════

make_plot_paired <- function(sp, taxname, df, pval, qval) {
    df$y <- df[[sp]]
    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(colour = "grey30", alpha = 0.8, size = 1.5) +
        scale_fill_d3() +
        scale_x_discrete(labels = c("LSD" = "Low-salt", "HSD" = "High-salt")) +
        theme_Publication() +
        theme(legend.position = "none") +
        labs(x = "Diet", y = "CLR abundance",
             title    = taxname,
             subtitle = paste0("p = ", formatC(pval, digits = 3, format = "g"),
                               "  |  q = ", formatC(qval, digits = 3, format = "g")))
}

save_plots <- function(res_sub, df_sub, filename) {
    if (nrow(res_sub) == 0) {
        message("  No species — skipping ", basename(filename))
        return(invisible(NULL))
    }
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_paired(res_sub$species[i], res_sub$Tax[i],
                         df_sub, res_sub$pval[i], res_sub$qval[i]))
    n  <- length(plist)
    nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("  Saved %d plots — %s", n, basename(filename)))
}

# All participants
all_up   <- res_all %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
all_down <- res_all %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("\nAll — increased: %d, decreased: %d\n", nrow(all_up), nrow(all_down)))
save_plots(all_up,   df_clr,     "results/microbiome/lmm/lmm_plots_all_increased.pdf")
save_plots(all_down, df_clr,     "results/microbiome/lmm/lmm_plots_all_decreased.pdf")

# Healthy
hlt_up   <- res_healthy %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
hlt_down <- res_healthy %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("Healthy — increased: %d, decreased: %d\n", nrow(hlt_up), nrow(hlt_down)))
save_plots(hlt_up,   df_healthy, "results/microbiome/lmm/lmm_plots_healthy_increased.pdf")
save_plots(hlt_down, df_healthy, "results/microbiome/lmm/lmm_plots_healthy_decreased.pdf")

# CKD/DKD
ckd_up   <- res_ckd %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
ckd_down <- res_ckd %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("CKD/DKD — increased: %d, decreased: %d\n", nrow(ckd_up), nrow(ckd_down)))
save_plots(ckd_up,   df_ckd,    "results/microbiome/lmm/lmm_plots_ckd_increased.pdf")
save_plots(ckd_down, df_ckd,    "results/microbiome/lmm/lmm_plots_ckd_decreased.pdf")

# ══════════════════════════════════════════════════════════════════════════════
# LACTOBACILLUS TARGETED ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

lacto_cols <- grep("^s__Lactobacillus_", species_cols, value = TRUE)
lacto_cols <- lacto_cols[vapply(lacto_cols,
    function(sp) sum(df_all[[sp]] > 0, na.rm = TRUE) >= 2, logical(1))]
cat(sprintf("\nLactobacillus species with ≥2 detections: %d\n", length(lacto_cols)))

cat("Running LMM — Lactobacillus species...\n")
lmm_lacto <- list()

for (sp in lacto_cols) {
    df_clr$y <- df_clr[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ visit + ur24_sodium + feces_bristol + (1 | participant_id),
                              data = df_clr, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) next
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) next
    r <- grep("^visitHSD$", rownames(coef_tab))
    if (length(r) == 0) next
    lmm_lacto[[length(lmm_lacto) + 1]] <- tibble(
        species  = sp,
        Tax      = gsub("_", " ", sub("s__", "", sp)),
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

res_lacto <- bind_rows(lmm_lacto) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    arrange(pval)

write.csv2(res_lacto, "results/microbiome/lmm/lmm_results_lactobacillus.csv", row.names = FALSE)
cat(sprintf("Saved lmm_results_lactobacillus.csv — %d significant\n",
            sum(res_lacto$pval < 0.05, na.rm = TRUE)))

sig_lacto <- res_lacto %>% filter(pval < 0.05)
if (nrow(sig_lacto) > 0) {
    plist_lacto <- lapply(seq_len(nrow(sig_lacto)), function(i)
        make_plot_paired(sig_lacto$species[i], sig_lacto$Tax[i],
                         df_clr, sig_lacto$pval[i], sig_lacto$qval[i]))
    n  <- length(plist_lacto); nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist_lacto, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = "results/microbiome/lmm/lmm_plots_lactobacillus.pdf",
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("Saved %d Lactobacillus plots", nrow(sig_lacto)))
} else {
    message("No significant Lactobacillus species (p < 0.05)")
}

message("All done.")
