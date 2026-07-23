# Combined SALT-3 + BEAM microbiome analysis — PER-PROTOCOL (post-hoc)
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Harmonised salt condition across studies:
#   "low"  = SALT-3 LSD  | BEAM V2 (baseline)
#   "high" = SALT-3 HSD  | BEAM V4 (4 weeks intervention)
#
# Per-protocol restriction: the ITT version of this analysis (assigned
# condition only) found ~0% between-study heterogeneity (I^2) in the
# species-level meta-analysis, i.e. SALT-3 and BEAM effects were consistent
# with a single common effect. Achieved 24h urine sodium delta (HSD-LSD for
# SALT-3; V4-V2, Volume x UrineSodium, for BEAM) shows SALT-3's dietary
# intervention succeeded in essentially every participant, while BEAM's
# salt-loading capsules did not (only 5/10 BEAM participants with paired 24h
# urine data show a positive delta — plausibly capsule non-compliance, see
# Total_NonCompliantDays in data/BEAM/intervention.RDS). Participants without
# a confirmed positive achieved delta are excluded below, before any section.
#
# Section 1: Beta diversity (Bray-Curtis PCoA + PERMANOVA)
# Section 2: Alpha diversity (Shannon LMM)
# Section 3: One-stage pooled LMM per species —
#            y ~ salt_condition + study + (1|participant_id), CLR-transformed
#            abundance. The low ITT heterogeneity justifies pooling instead of
#            the two-stage per-study + random-effects meta-analysis.
#            Species are selected via a prevalence filter applied to the
#            pooled sample (not per study — with only 5 per-protocol BEAM
#            participants, a per-study bar is too easily cleared on the BEAM
#            side alone); FDR is applied once across all p-values (no
#            splitting by effect direction)

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(vegan)
library(ape)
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

# Condition fill colours (boxes); points are always grey30
cond_colors <- c("low" = "#1F77B4FF", "high" = "#FF7F0EFF")

dir.create("results/microbiome/combined", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════

# ── BEAM placebo participant IDs ───────────────────────────────────────────────
beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

# ── MetaPhlAn merged ──────────────────────────────────────────────────────────
mp_raw <- read_tsv("data/processed_data/metaphlan_merged.txt", show_col_types = FALSE)

# Species-level rows only, samples × species matrix
mat_full <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name),
           !grepl("\\|s__GGB", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    column_to_rownames("Tax") %>%
    t() %>%
    as.data.frame()

# ── Metadata ──────────────────────────────────────────────────────────────────
meta <- tibble(sample_id = rownames(mat_full)) %>%
    mutate(
        study = if_else(grepl("^BEAM_", sample_id), "BEAM", "SALT3"),
        participant_id = case_when(
            study == "BEAM"  ~ str_remove(sample_id, "_V[0-9]+$"),
            study == "SALT3" ~ str_remove(sample_id, "_(HSD|LSD)$")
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
    ) %>%
    mutate(
        salt_condition = factor(salt_condition, levels = c("low", "high")),
        study          = factor(study, levels = c("SALT3", "BEAM"))
    )

# Require each participant to have both low and high (paired for LMM)
paired_ids <- meta %>%
    group_by(participant_id) %>%
    filter(any(salt_condition == "low") & any(salt_condition == "high")) %>%
    pull(participant_id) %>%
    unique()

meta <- meta %>% filter(participant_id %in% paired_ids)
mat  <- mat_full[meta$sample_id, ]

cat(sprintf("Samples: %d  |  Participants: %d  |  SALT3: %d  |  BEAM: %d\n",
            nrow(meta), n_distinct(meta$participant_id),
            sum(meta$study == "SALT3"), sum(meta$study == "BEAM")))
cat("Condition counts:\n")
print(table(meta$study, meta$salt_condition))

# ══════════════════════════════════════════════════════════════════════════════
# PER-PROTOCOL FILTER — confirmed salt exposure
# ══════════════════════════════════════════════════════════════════════════════

# SALT-3: achieved 24h urine sodium delta (HSD - LSD), directly measured
salt3_delta <- read_delim("data/SALT/SALT-3_export_20250912.csv", delim = ";",
                          show_col_types = FALSE, locale = locale(encoding = "UTF-8")) %>%
    transmute(participant_id    = paste0("S", `Participant Id`),
              achieved_delta_na = as.numeric(hs_ur24_sodium) - as.numeric(ls_ur24_sodium)) %>%
    filter(!is.na(achieved_delta_na))

# BEAM: achieved 24h urine sodium delta (V4 - V2), reconstructed from
# collection volume (urinesamples.RDS) x sodium concentration (lab_results.RDS)
# — the spot UrineSodium value alone is too noisy to use as a compliance check.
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

n_before <- meta %>% distinct(participant_id, study) %>% count(study, name = "n_itt")
meta <- meta %>% filter(participant_id %in% pp_ids)
mat  <- mat_full[meta$sample_id, ]
n_after <- meta %>% distinct(participant_id, study) %>% count(study, name = "n_perprotocol")

cat("\nPer-protocol filter (achieved 24h urine sodium delta > 0):\n")
print(left_join(n_before, n_after, by = "study"))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BETA DIVERSITY
# ══════════════════════════════════════════════════════════════════════════════

bray   <- vegdist(mat, method = "bray")
pcoord <- pcoa(bray, correction = "cailliez")

pct    <- round(pcoord$values$Rel_corr_eig[1:2] * 100, 1)
pcoa_df <- as.data.frame(pcoord$vectors[, 1:2]) %>%
    setNames(c("PC1", "PC2")) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta, by = "sample_id")

# Per-participant centroids for low → high arrows
centroids <- pcoa_df %>%
    group_by(participant_id, study, salt_condition) %>%
    summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

arrows_hi <- centroids %>%
    pivot_wider(names_from = salt_condition, values_from = c(PC1, PC2)) %>%
    filter(!is.na(PC1_low) & !is.na(PC1_high))

p_pcoa <- ggplot(pcoa_df, aes(x = PC1, y = PC2)) +
    geom_segment(data = arrows_hi,
                 aes(x = PC1_low, y = PC2_low, xend = PC1_high, yend = PC2_high,
                     colour = study),
                 arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
                 alpha = 0.4, linewidth = 0.4) +
    geom_point(aes(colour = study, shape = salt_condition), size = 2, alpha = 0.85) +
    scale_colour_manual(values = c("SALT3" = "#1F77B4FF", "BEAM" = "#FF7F0EFF"),
                        name = "Study") +
    scale_shape_manual(values = c("low" = 19, "high" = 17),
                       name = "Salt condition") +
    labs(x = sprintf("PC1 (%.1f%%)", pct[1]),
         y = sprintf("PC2 (%.1f%%)", pct[2]),
         title = "Bray-Curtis PCoA — SALT-3 + BEAM combined") +
    theme_Publication()

ggsave("results/microbiome/combined/pcoa_combined.pdf", p_pcoa,
       width = 7, height = 6, device = cairo_pdf)
cat("Saved: pcoa_combined.pdf\n")

# ── PERMANOVA ─────────────────────────────────────────────────────────────────
set.seed(42)
perm_hl <- adonis2(bray ~ salt_condition + study,
                   data         = meta,
                   strata       = meta$participant_id,
                   by           = "term",
                   permutations = 999)
cat("\nPERMANOVA — high vs low (both studies):\n")
print(perm_hl)
write.csv2(as.data.frame(perm_hl),
           "results/microbiome/combined/permanova_high_vs_low.csv")

# ── Within-person Bray-Curtis distances ───────────────────────────────────────
bray_mat <- as.matrix(bray)

dist_df <- meta %>%
    select(participant_id, study, salt_condition, sample_id) %>%
    pivot_wider(names_from = salt_condition, values_from = sample_id) %>%
    filter(!is.na(low) & !is.na(high)) %>%
    mutate(bc_low_high = map2_dbl(low, high, ~ bray_mat[.x, .y]))

p_dist <- ggplot(dist_df, aes(x = study, y = bc_low_high, fill = study)) +
    geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    geom_jitter(colour = "grey30", width = 0.15, size = 1.5, alpha = 0.8) +
    scale_fill_manual(values = c("SALT3" = "#1F77B4FF", "BEAM" = "#FF7F0EFF"),
                      guide = "none") +
    labs(x = "", y = "Bray-Curtis distance (low vs high salt)",
         title = "Within-person microbiome shift under salt intervention") +
    theme_Publication()

ggsave("results/microbiome/combined/braydist_low_vs_high.pdf", p_dist,
       width = 4, height = 5, device = cairo_pdf)
cat("Saved: braydist_low_vs_high.pdf\n")

wt <- wilcox.test(bc_low_high ~ study, data = dist_df)
cat(sprintf("\nWilcoxon SALT3 vs BEAM Bray-Curtis distance: p = %s\n", fmt_p(wt$p.value)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: ALPHA DIVERSITY (SHANNON)
# ══════════════════════════════════════════════════════════════════════════════

shannon_df <- meta %>%
    mutate(shannon = diversity(mat[sample_id, ], index = "shannon"))

fit_alpha  <- lmer(shannon ~ salt_condition + study + (1 | participant_id),
                   data = shannon_df, REML = FALSE)
alpha_coef <- summary(fit_alpha)$coefficients
cat("\nAlpha diversity LMM (Shannon):\n")
print(round(alpha_coef, 4))
write.csv2(as.data.frame(alpha_coef),
           "results/microbiome/combined/shannon_lmm.csv")

p_shannon <- ggplot(shannon_df,
                    aes(x = salt_condition, y = shannon, fill = salt_condition)) +
    geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    geom_jitter(aes(shape = study), colour = "grey30",
               position = position_jitter(width = 0.15, seed = 1), size = 1.5, alpha = 0.8) +
    scale_fill_manual(values = cond_colors, guide = "none") +
    scale_shape_manual(values = c("SALT3" = 16, "BEAM" = 17), name = "Study") +
    labs(x = "", y = "Shannon diversity",
         title = "Alpha diversity by salt condition (pooled)") +
    theme_Publication()

ggsave("results/microbiome/combined/shannon_combined.pdf", p_shannon,
       width = 6, height = 5, device = cairo_pdf)
cat("Saved: shannon_combined.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: TWO-STAGE META-ANALYSIS PER SPECIES
# ══════════════════════════════════════════════════════════════════════════════

df_wide <- as.data.frame(mat) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta, by = "sample_id")

# ── CLR-transform ──────────────────────────────────────────────────────────────
# Centered log-ratio, computed over the full composition (all species, incl.
# unclassified GGB bins) so the per-sample geometric mean reflects the true
# simplex, not just the subset of species later tested.
mat_allsp_full <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    column_to_rownames("Tax") %>%
    t() %>%
    as.data.frame()

clr_pseudo <- 0.01
all_species_cols <- colnames(mat_allsp_full)

clr_log_mat <- log2(as.matrix(mat_allsp_full[meta$sample_id, all_species_cols]) + clr_pseudo)
clr_mat     <- clr_log_mat - rowMeans(clr_log_mat)
colnames(clr_mat) <- all_species_cols

mat_clr <- as_tibble(clr_mat, rownames = "sample_id")

df_clr <- meta %>% left_join(mat_clr, by = "sample_id")

# ── Prevalence filter — pooled across both studies ─────────────────────────────
# Reduces the species tested to those with adequate signal in the pooled
# per-protocol sample, which shrinks the FDR family size without touching the
# p-values themselves (the filter uses raw abundance, not the test statistic).
# Applied on the pooled sample rather than independently per study: with only
# 5 per-protocol BEAM participants, a per-study bar could be cleared by a
# species detected in a single BEAM participant.
abund_thr <- 0.05
prev_thr  <- 0.20
species_cols <- colnames(mat)
species_cols <- species_cols[!grepl("^s__GGB", species_cols)]

prev_in_cond <- function(cond, sp) {
    sub_df <- df_wide %>% filter(salt_condition == cond)
    if (nrow(sub_df) == 0) return(FALSE)
    sum(sub_df[[sp]] > abund_thr, na.rm = TRUE) / nrow(sub_df) >= prev_thr
}

pass <- vapply(species_cols, function(sp)
    prev_in_cond("low", sp) | prev_in_cond("high", sp), logical(1))

species_keep <- species_cols[pass]
cat(sprintf("\nSpecies passing prevalence filter (pooled): %d / %d\n",
            length(species_keep), length(species_cols)))

# ── One-stage pooled LMM: y ~ salt_condition + study + (1|participant_id) ─────
# Replaces the two-stage per-study + random-effects meta-analysis used in the
# ITT version — the ITT analysis found ~0% between-study heterogeneity, so a
# single pooled model (with study retained as a covariate) is preferred here.
fit_pooled_lmm <- function(df, sp) {
    p_col  <- "Pr(>|t|)"
    df$y   <- df[[sp]]
    fit <- tryCatch(
        suppressWarnings(lmer(y ~ salt_condition + study + (1 | participant_id),
                              data = df, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) return(NULL)
    r <- grep("^salt_conditionhigh$", rownames(coef_tab))
    if (length(r) == 0) return(NULL)
    tibble(
        species  = sp,
        Tax      = gsub("_", " ", sub("s__", "", sp)),
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

cat("\nRunning pooled per-protocol LMMs...\n")
res_all <- bind_rows(lapply(species_keep, function(sp) fit_pooled_lmm(df_clr, sp)))
if (nrow(res_all) > 0) {
    res_all <- res_all %>%
        mutate(qval = p.adjust(pval, method = "fdr"),
               sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                                pval < 0.05 ~ "*", TRUE ~ "")) %>%
        arrange(pval)
}

cat(sprintf("Modelled species: %d / %d (rest failed to converge)\n",
            nrow(res_all), length(species_keep)))
cat(sprintf("Significant (p < 0.05): %d | (q < 0.05): %d\n",
            sum(res_all$pval < 0.05, na.rm = TRUE), sum(res_all$qval < 0.05, na.rm = TRUE)))

write.csv2(res_all, "results/microbiome/combined/lmm_results_combined.csv",
           row.names = FALSE)

# ── Plot helpers ───────────────────────────────────────────────────────────────
make_plot_combined <- function(sp, taxname, df, pval, qval) {
    df$y    <- df[[sp]]
    df_plot <- df %>% filter(!is.na(y))

    line_df <- df_plot %>%
        group_by(participant_id) %>%
        filter(n() == 2) %>%
        ungroup()

    ggplot(df_plot, aes(x = salt_condition, y = y)) +
        geom_line(data = line_df,
                  aes(group = participant_id),
                  colour = "grey60", alpha = 0.5, linewidth = 0.4) +
        geom_boxplot(aes(fill = salt_condition), alpha = 0.45,
                     outlier.shape = NA, width = 0.55) +
        geom_point(aes(shape = study), colour = "grey30", size = 1.2, alpha = 0.8,
                   position = position_jitter(width = 0.08, seed = 1)) +
        scale_fill_manual(values = cond_colors, guide = "none") +
        scale_shape_manual(values = c("SALT3" = 16, "BEAM" = 17), name = "Study") +
        labs(
            title    = taxname,
            subtitle = sprintf("Per-protocol (pooled): p = %s | q = %s", fmt_p(pval), fmt_p(qval)),
            x        = "",
            y        = "CLR abundance"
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
           width = nc * 4, height = nr * 3.5, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

plot_group <- function(res_sub, df_sub, filename) {
    if (nrow(res_sub) == 0) return(invisible(NULL))
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_combined(res_sub$species[i], res_sub$Tax[i],
                           df_sub, res_sub$pval[i], res_sub$qval[i]))
    arrange_and_save(plist, filename)
    message(sprintf("  Saved %d plots — %s", nrow(res_sub), basename(filename)))
}

# ── Plots: pooled high vs low, split by direction of the pooled effect ────────
hi_up   <- res_all %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
hi_down <- res_all %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("\nHigh vs low (per-protocol) — increased: %d, decreased: %d\n",
            nrow(hi_up), nrow(hi_down)))
plot_group(hi_up,   df_clr, "results/microbiome/combined/lmm_plots_high_increased.pdf")
plot_group(hi_down, df_clr, "results/microbiome/combined/lmm_plots_high_decreased.pdf")

message("\nDone. All outputs written to results/microbiome/combined/")
