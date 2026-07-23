# Beta and alpha diversity — SALT-3
# Barbara Verhaar, bjh.verhaar@gmail.com
# Bray-Curtis PCoA (shotgun; no phylogenetic tree)
# Arrows connect paired LSD → HSD samples to visualise diet-driven shift
# Subgroup analyses: all participants, Healthy only, CKD/DKD (pooled)

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(vegan)
library(ape)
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

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

# ── Data ───────────────────────────────────────────────────────────────────────
demo <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit %in% c("HSD", "LSD"), !is.na(sample_id)) %>%
    mutate(
        diagnosis_group2 = case_when(
            diagnosis_group == "Healthy"          ~ "Healthy",
            diagnosis_group %in% c("CKD", "DKD") ~ "CKD/DKD"
        ) %>% factor(levels = c("Healthy", "CKD/DKD")),
        visit = factor(visit, levels = c("LSD", "HSD"))
    )

# ── MetaPhlAn — samples × species matrix ──────────────────────────────────────
mp_raw <- read_tsv("data/processed_data/metaphlan_salt.txt", show_col_types = FALSE)

mat_full <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    column_to_rownames("Tax") %>%
    t() %>%
    as.data.frame()

# Align metadata rows to matrix, keep only paired samples
meta <- demo %>%
    filter(sample_id %in% rownames(mat_full)) %>%
    group_by(participant_id) %>%
    filter(n_distinct(visit) == 2) %>%
    ungroup()

mat <- mat_full[meta$sample_id, ]

cat(sprintf("Samples: %d  |  Participants: %d\n", nrow(mat), n_distinct(meta$participant_id)))
cat("N per group × diet:\n")
print(table(meta$diagnosis_group2, meta$visit))

dir.create("results/microbiome/betadiversity", recursive = TRUE, showWarnings = FALSE)

# ── Core functions ─────────────────────────────────────────────────────────────

# Run Bray-Curtis → PCoA → paired PERMANOVA for a given sample subset.
# Returns a list with all objects needed for plotting and reporting.
run_pcoa <- function(mat_sub, meta_sub) {
    bray   <- vegdist(mat_sub, method = "bray")
    pcoord <- pcoa(bray, correction = "cailliez")
    ev     <- pcoord$values
    expl_var <- if (!is.null(ev$Rel_corr_eig) && !anyNA(ev$Rel_corr_eig[1:2])) {
        ev$Rel_corr_eig * 100
    } else {
        ev$Relative_eig * 100
    }

    set.seed(1234)
    perm   <- adonis2(bray ~ visit, data = meta_sub,
                      strata = meta_sub$participant_id, by = "term")
    p_perm <- perm["visit", "Pr(>F)"]

    df_pc <- as.data.frame(pcoord$vectors[, c("Axis.1", "Axis.2")]) %>%
        rownames_to_column("sample_id") %>%
        left_join(meta_sub, by = "sample_id")

    # Arrow endpoints: one row per participant with LSD and HSD coordinates
    df_arrows <- df_pc %>%
        select(participant_id, visit, Axis.1, Axis.2, diagnosis_group2) %>%
        pivot_wider(names_from = visit, values_from = c(Axis.1, Axis.2),
                    names_glue = "{.value}_{visit}")

    list(bray = bray, expl_var = expl_var, perm = perm, p_perm = p_perm,
         df_pc = df_pc, df_arrows = df_arrows)
}

# PCoA scatter with LSD→HSD arrows and 80%-norm ellipses per diet.
# add_shape = TRUE  : encode diagnosis_group2 as point shape (combined plot).
# facet     = TRUE  : facet by diagnosis_group2.
# annot_df          : data frame with columns diagnosis_group2 + label for
#                     per-facet annotations (avoids annotate() repeating on
#                     every facet). If NULL, a single annotate() is used.
make_pcoa_plot <- function(res, title, add_shape = FALSE, facet = FALSE,
                           annot_df = NULL) {
    p <- ggplot(res$df_pc, aes(Axis.1, Axis.2)) +
        geom_segment(data = res$df_arrows,
                     aes(x = Axis.1_LSD, y = Axis.2_LSD,
                         xend = Axis.1_HSD, yend = Axis.2_HSD),
                     arrow  = arrow(length = unit(0.14, "cm"), type = "closed"),
                     color  = "grey55", alpha = 0.55, linewidth = 0.35) +
        stat_ellipse(aes(color = visit), type = "norm", level = 0.8,
                     linewidth = 0.6, linetype = "dashed") +
        scale_color_d3() +
        scale_fill_d3() +
        xlab(paste0("PCo1 (", round(res$expl_var[1], 1), "%)")) +
        ylab(paste0("PCo2 (", round(res$expl_var[2], 1), "%)")) +
        labs(color = "Diet", title = title) +
        theme_Publication()

    if (!is.null(annot_df)) {
        p <- p + geom_text(data       = annot_df,
                           mapping    = aes(x = Inf, y = Inf, label = label),
                           hjust      = 1.05, vjust = 1.8,
                           size       = 3.2, colour = "grey30",
                           inherit.aes = FALSE)
    } else {
        p <- p + annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.8,
                          size = 3.2, colour = "grey30",
                          label = paste0("PERMANOVA p = ", fmt_p(res$p_perm)))
    }

    if (add_shape) {
        p <- p +
            geom_point(aes(color = visit, shape = diagnosis_group2),
                       size = 2.5, alpha = 0.85) +
            scale_shape_manual(values = c("Healthy" = 16, "CKD/DKD" = 17)) +
            labs(shape = "Group")
    } else {
        p <- p + geom_point(aes(color = visit), size = 2.5, alpha = 0.85)
    }

    if (facet) p <- p + facet_wrap(~diagnosis_group2)
    p
}

# ── All participants — combined ordination ─────────────────────────────────────
res_all <- run_pcoa(mat, meta)

cat(sprintf("\nPERMANOVA — all participants: R2 = %.3f, p = %s\n",
            res_all$perm["visit", "R2"], fmt_p(res_all$p_perm)))

# Plot A: single panel, shape = diagnosis group
p_all <- make_pcoa_plot(res_all,
                        title    = "Bray-Curtis PCoA — All participants",
                        add_shape = TRUE)
ggsave(p_all, filename = "results/microbiome/betadiversity/pcoa_all.pdf",
       width = 6, height = 5)

# ── Healthy — subgroup ordination ──────────────────────────────────────────────
meta_h <- meta %>% filter(diagnosis_group2 == "Healthy")
mat_h  <- mat[meta_h$sample_id, ]
res_h  <- run_pcoa(mat_h, meta_h)

cat(sprintf("PERMANOVA — Healthy: R2 = %.3f, p = %s\n",
            res_h$perm["visit", "R2"], fmt_p(res_h$p_perm)))

p_healthy <- make_pcoa_plot(res_h, title = "Bray-Curtis PCoA — Healthy")
ggsave(p_healthy, filename = "results/microbiome/betadiversity/pcoa_healthy.pdf",
       width = 6, height = 5)

# ── CKD/DKD — subgroup ordination ─────────────────────────────────────────────
meta_c <- meta %>% filter(diagnosis_group2 == "CKD/DKD")
mat_c  <- mat[meta_c$sample_id, ]
res_c  <- run_pcoa(mat_c, meta_c)

cat(sprintf("PERMANOVA — CKD/DKD: R2 = %.3f, p = %s\n",
            res_c$perm["visit", "R2"], fmt_p(res_c$p_perm)))

p_ckd <- make_pcoa_plot(res_c, title = "Bray-Curtis PCoA — CKD/DKD")
ggsave(p_ckd, filename = "results/microbiome/betadiversity/pcoa_ckd.pdf",
       width = 6, height = 5)

# Plot B: faceted by diagnosis group — per-group PERMANOVA labels via annot_df
perm_labels <- tibble(
    diagnosis_group2 = factor(c("Healthy", "CKD/DKD"), levels = c("Healthy", "CKD/DKD")),
    label = c(paste0("PERMANOVA p = ", fmt_p(res_h$p_perm)),
              paste0("PERMANOVA p = ", fmt_p(res_c$p_perm)))
)
p_facet <- make_pcoa_plot(res_all,
                          title    = "Bray-Curtis PCoA — by diagnosis group",
                          facet    = TRUE,
                          annot_df = perm_labels)
ggsave(p_facet, filename = "results/microbiome/betadiversity/pcoa_faceted.pdf",
       width = 9, height = 5)

# ── Combined subgroup panel ────────────────────────────────────────────────────
p_subgroups <- ggarrange(p_healthy, p_ckd,
                         labels = c("A", "B"),
                         common.legend = TRUE, legend = "bottom",
                         ncol = 2)
ggsave(p_subgroups, filename = "results/microbiome/betadiversity/pcoa_subgroups.pdf",
       width = 11, height = 5)

# ── PERMANOVA summary table ────────────────────────────────────────────────────
perm_summary <- tibble(
    group     = c("All participants", "Healthy", "CKD/DKD"),
    n_samples = c(nrow(mat), nrow(mat_h), nrow(mat_c)),
    R2        = c(res_all$perm["visit", "R2"],
                  res_h$perm["visit",   "R2"],
                  res_c$perm["visit",   "R2"]),
    p_value   = c(res_all$p_perm, res_h$p_perm, res_c$p_perm)
) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))

print(perm_summary)
write.csv2(perm_summary, "results/microbiome/betadiversity/permanova_summary.csv",
           row.names = FALSE)

# ── Alpha diversity — Shannon ──────────────────────────────────────────────────
# Shannon computed on MetaPhlAn relative abundances; vegan normalises internally.
shannon <- vegan::diversity(mat, index = "shannon")

df_shan <- tibble(sample_id = names(shannon), shannon = as.numeric(shannon)) %>%
    left_join(meta, by = "sample_id")

# LMM: paired diet effect
fit_shan <- lmer(shannon ~ visit + (1 | participant_id), data = df_shan)
p_shan   <- summary(fit_shan)$coefficients[2, 5]
cat(sprintf("\nShannon LMM — HSDdiet: p = %s\n", fmt_p(p_shan)))

# Paired boxplot (D3 palette, consistent with 4_lmm_microbes.R)
p_shannon <- ggplot(df_shan, aes(x = visit, y = shannon)) +
    geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                 width = 0.5, color = "grey30") +
    geom_line(aes(group = participant_id), color = "grey50",
              alpha = 0.5, linewidth = 0.4) +
    geom_point(aes(color = visit), alpha = 0.8, size = 1.8) +
    facet_wrap(~diagnosis_group2) +
    scale_fill_d3() +
    scale_color_d3() +
    scale_x_discrete(labels = c("LSD" = "Low-salt", "HSD" = "High-salt")) +
    theme_Publication() +
    theme(legend.position = "none") +
    labs(x = "Diet", y = "Shannon index",
         title = "Shannon alpha diversity",
         subtitle = paste0("LMM diet p = ", fmt_p(p_shan)))

ggsave(p_shannon, filename = "results/microbiome/betadiversity/shannon_diversity.pdf",
       width = 8, height = 5)

# Shannon per subgroup LMM
fit_shan_h <- lmer(shannon ~ visit + (1 | participant_id),
                   data = df_shan %>% filter(diagnosis_group2 == "Healthy"))
fit_shan_c <- lmer(shannon ~ visit + (1 | participant_id),
                   data = df_shan %>% filter(diagnosis_group2 == "CKD/DKD"))

shan_summary <- tibble(
    group   = c("All", "Healthy", "CKD/DKD"),
    mean_lsd = c(
        mean(df_shan$shannon[df_shan$visit == "LSD"]),
        mean(df_shan$shannon[df_shan$visit == "LSD" & df_shan$diagnosis_group2 == "Healthy"]),
        mean(df_shan$shannon[df_shan$visit == "LSD" & df_shan$diagnosis_group2 == "CKD/DKD"])
    ),
    mean_hsd = c(
        mean(df_shan$shannon[df_shan$visit == "HSD"]),
        mean(df_shan$shannon[df_shan$visit == "HSD" & df_shan$diagnosis_group2 == "Healthy"]),
        mean(df_shan$shannon[df_shan$visit == "HSD" & df_shan$diagnosis_group2 == "CKD/DKD"])
    ),
    p_lmm = c(
        summary(fit_shan)$coefficients[2, 5],
        summary(fit_shan_h)$coefficients[2, 5],
        summary(fit_shan_c)$coefficients[2, 5]
    )
) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))

print(shan_summary)
write.csv2(shan_summary, "results/microbiome/betadiversity/shannon_summary.csv",
           row.names = FALSE)

message("Done. Plots and tables written to results/microbiome/betadiversity/")

# ── Delta Bray-Curtis (within-person LSD → HSD distance) ──────────────────────
# For each participant: extract the Bray-Curtis distance between their two samples.
# This quantifies how much each individual's microbiome shifted with the diet change.
braymat <- as.matrix(res_all$bray)

# All pairwise combinations of sample IDs
all_comb  <- t(combn(rownames(braymat), 2, simplify = TRUE))
data_long <- data.frame(sampleID1 = all_comb[, 1],
                        sampleID2 = all_comb[, 2],
                        stringsAsFactors = FALSE)

# Keep only within-participant HSD↔LSD pairs.
# combn orders lexicographically, so _HSD always lands in sampleID1 (H < L).
data_long <- data_long %>%
    filter(
        str_detect(sampleID1, "_HSD$"),
        str_detect(sampleID2, "_LSD$"),
        str_remove(sampleID1, "_HSD$") == str_remove(sampleID2, "_LSD$")
    ) %>%
    mutate(sample_prefix = str_remove(sampleID1, "_HSD$"))

for (a in seq_len(nrow(data_long))) {
    data_long$distance[a] <- braymat[data_long$sampleID1[a], data_long$sampleID2[a]]
}

# Join participant metadata via the shared prefix (= participant code without diet suffix)
delta_bray <- data_long %>%
    left_join(
        meta %>%
            filter(str_detect(sample_id, "_HSD$")) %>%
            mutate(sample_prefix = str_remove(sample_id, "_HSD$")) %>%
            select(participant_id, sample_prefix, diagnosis_group2),
        by = "sample_prefix"
    )

saveRDS(delta_bray, "data/processed_data/braydistance_delta_LSD_HSD.rds")
write.csv2(delta_bray, "results/microbiome/betadiversity/braydistance_delta.csv",
           row.names = FALSE)

cat(sprintf("\nDelta Bray-Curtis — n = %d participants\n", nrow(delta_bray)))
print(delta_bray %>%
    group_by(diagnosis_group2) %>%
    summarise(n = n(), mean = round(mean(distance), 3), sd = round(sd(distance), 3),
              .groups = "drop"))

# Compare delta Bray-Curtis between Healthy and CKD/DKD (Wilcoxon)
wt <- wilcox.test(distance ~ diagnosis_group2, data = delta_bray)
cat(sprintf("Wilcoxon test Healthy vs CKD/DKD: p = %s\n", fmt_p(wt$p.value)))

(p_delta_bray <- ggplot(delta_bray,
                         aes(x = diagnosis_group2, y = distance, fill = diagnosis_group2)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.5, color = "grey30") +
    geom_jitter(aes(color = diagnosis_group2), width = 0.15, size = 2.2, alpha = 0.75) +
    scale_fill_d3() +
    scale_color_d3() +
    annotate("text", x = 1.5, y = max(delta_bray$distance) * 1.05,
             label = paste0("p = ", fmt_p(wt$p.value)), size = 3.5) +
    labs(x = "", y = "Bray-Curtis distance (LSD → HSD)",
         title = "Within-person microbiome change: LSD → HSD") +
    theme_Publication() +
    theme(legend.position = "none"))

ggsave(p_delta_bray, filename = "results/microbiome/betadiversity/delta_braycurtis.pdf",
       width = 5, height = 5, device = cairo_pdf)

message("Delta Bray-Curtis done.")

# ── Carryover analysis — Bray-Curtis ──────────────────────────────────────────
# Two complementary tests:
# (1) Wilcoxon: does delta Bray-Curtis differ by sequence (HSD_first vs LSD_first)?
# (2) PERMANOVA with visit × sequence interaction on the full distance matrix.

# Derive period (1 = first diet visit, 2 = second) from visit dates within each participant
meta_seq <- meta %>%
    filter(!is.na(randomization_group)) %>%
    mutate(date_visit_parsed = dmy(date_visit)) %>%
    group_by(participant_id) %>%
    mutate(period = factor(rank(date_visit_parsed), levels = c(1, 2))) %>%
    ungroup() %>%
    mutate(randomization_group = factor(randomization_group,
                                        levels = c("HSD_first", "LSD_first")))

cat(sprintf("\nCarryover — Bray-Curtis: %d participants with sequence data\n",
            n_distinct(meta_seq$participant_id)))
print(table(unique(meta_seq[, c("participant_id", "randomization_group")])$randomization_group))

# (1) Delta Bray-Curtis by sequence group
delta_bray_seq <- delta_bray %>%
    left_join(meta_seq %>%
                  filter(!duplicated(participant_id)) %>%
                  select(participant_id, randomization_group),
              by = "participant_id") %>%
    filter(!is.na(randomization_group))

wt_seq <- wilcox.test(distance ~ randomization_group, data = delta_bray_seq, exact = FALSE)
cat(sprintf("Wilcoxon delta Bray-Curtis — HSD_first vs LSD_first: p = %s\n",
            fmt_p(wt_seq$p.value)))

print(delta_bray_seq %>%
    group_by(randomization_group) %>%
    summarise(n    = n(),
              mean = round(mean(distance), 3),
              sd   = round(sd(distance),   3),
              .groups = "drop"))

p_carryover_bray <- ggplot(delta_bray_seq,
                            aes(x = randomization_group, y = distance,
                                fill = randomization_group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.5, color = "grey30") +
    geom_jitter(aes(color = randomization_group), width = 0.15, size = 2.2, alpha = 0.75) +
    scale_fill_manual(values  = c("HSD_first" = "#1F77B4FF", "LSD_first" = "#FF7F0EFF")) +
    scale_color_manual(values = c("HSD_first" = "#1F77B4FF", "LSD_first" = "#FF7F0EFF")) +
    scale_x_discrete(labels = c("HSD_first" = "HSD first", "LSD_first" = "LSD first")) +
    annotate("text", x = 1.5, y = max(delta_bray_seq$distance, na.rm = TRUE) * 1.07,
             label = paste0("p = ", fmt_p(wt_seq$p.value)), size = 3.5) +
    labs(x = "", y = "Bray-Curtis distance (LSD → HSD)",
         title = "Δ Microbiome by sequence (carryover check)") +
    theme_Publication() +
    theme(legend.position = "none")

ggsave(p_carryover_bray,
       filename = "results/microbiome/betadiversity/carryover_delta_braycurtis.pdf",
       width = 5, height = 5, device = cairo_pdf)

# (2) PERMANOVA with visit × sequence interaction — community-level carryover test
mat_seq  <- mat[meta_seq$sample_id, ]
bray_seq <- vegdist(mat_seq, method = "bray")

set.seed(1234)
perm_carryover <- adonis2(
    bray_seq ~ visit * randomization_group + period,
    data   = meta_seq,
    strata = meta_seq$participant_id,
    by     = "term"
)
cat("\nPERMANOVA carryover test (visit × sequence interaction):\n")
print(perm_carryover)

carryover_summary <- tibble(
    term    = rownames(perm_carryover),
    R2      = round(perm_carryover[, "R2"],      4),
    p_value = round(perm_carryover[, "Pr(>F)"],  4)
) %>% filter(!is.na(p_value))
write.csv2(carryover_summary,
           "results/microbiome/betadiversity/carryover_permanova.csv",
           row.names = FALSE)

message("Carryover (Bray-Curtis) analysis done.")

# ── Correlate Δ Bray-Curtis with Δ blood pressure (LSD → HSD) ─────────────────
bp <- readRDS("data/processed_data/SALT3_long_bp.rds")

delta_bp <- bp %>%
    filter(visit %in% c("LSD", "HSD")) %>%
    select(participant_id, visit, mean_sys_bp, mean_dia_bp, MAP) %>%
    pivot_wider(names_from  = visit,
                values_from = c(mean_sys_bp, mean_dia_bp, MAP)) %>%
    transmute(
        participant_id,
        delta_sys      = mean_sys_bp_HSD - mean_sys_bp_LSD,
        delta_dia      = mean_dia_bp_HSD - mean_dia_bp_LSD,
        delta_map      = MAP_HSD         - MAP_LSD,
        salt_sensitive = factor(
            ifelse(delta_map >= 8, "Salt-sensitive", "Salt-resistant"),
            levels = c("Salt-resistant", "Salt-sensitive")
        )
    )

df_corr <- delta_bray %>%
    left_join(delta_bp, by = "participant_id") %>%
    filter(!is.na(delta_map), !is.na(distance))

cat(sprintf("\nCorrelation n = %d participants with paired microbiome + BP data\n",
            nrow(df_corr)))

# ── Scatter plot helper ────────────────────────────────────────────────────────
spear <- function(x, y) cor.test(x, y, method = "spearman", exact = FALSE)

make_cor_plot <- function(df, y_col, y_lab, title) {
    ct  <- spear(df$distance, df[[y_col]])
    lbl <- paste0("rho = ", round(ct$estimate, 2),
                  "\np = ",  fmt_p(ct$p.value))
    ggplot(df, aes(x = distance, y = .data[[y_col]])) +
        geom_hline(yintercept = 0, color = "grey70",
                   linewidth = 0.4, linetype = "dashed") +
        geom_smooth(method = "lm", se = TRUE, color = "grey50",
                    linewidth = 0.7, alpha = 0.15, fill = "grey80") +
        geom_point(aes(color = diagnosis_group2), size = 2.5, alpha = 0.85) +
        scale_color_d3() +
        annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                 label = lbl, size = 3.3, colour = "grey30") +
        labs(x = "Bray-Curtis distance (LSD → HSD)",
             y = y_lab, title = title, color = "") +
        theme_Publication()
}

p_cor_map <- make_cor_plot(df_corr, "delta_map",
                           "ΔMAP (mmHg, HSD − LSD)",
                           "Δ Microbiome vs Δ MAP")
p_cor_sys <- make_cor_plot(df_corr, "delta_sys",
                           "Δ Systolic BP (mmHg)",
                           "Δ Microbiome vs Δ Systolic BP")
p_cor_dia <- make_cor_plot(df_corr, "delta_dia",
                           "Δ Diastolic BP (mmHg)",
                           "Δ Microbiome vs Δ Diastolic BP")

# ── Δ Bray-Curtis by salt sensitivity status ───────────────────────────────────
wt_ss <- wilcox.test(distance ~ salt_sensitive, data = df_corr, exact = FALSE)

p_ss_bray <- ggplot(df_corr,
                    aes(x = salt_sensitive, y = distance, fill = salt_sensitive)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5,
                 width = 0.5, color = "grey30") +
    geom_jitter(aes(color = salt_sensitive),
                width = 0.15, size = 2.2, alpha = 0.75) +
    scale_fill_manual(values  = c("Salt-resistant" = "#1F77B4FF",
                                  "Salt-sensitive"  = "#FF7F0EFF")) +
    scale_color_manual(values = c("Salt-resistant" = "#1F77B4FF",
                                  "Salt-sensitive"  = "#FF7F0EFF")) +
    annotate("text", x = 1.5, y = max(df_corr$distance, na.rm = TRUE) * 1.07,
             label = paste0("p = ", fmt_p(wt_ss$p.value)), size = 3.5) +
    labs(x = "", y = "Bray-Curtis distance (LSD → HSD)",
         title = "Δ Microbiome by salt sensitivity") +
    theme_Publication() +
    theme(legend.position = "none")

# ── Combined panel ─────────────────────────────────────────────────────────────
p_corr_panel <- ggarrange(p_cor_map, p_cor_sys, p_cor_dia, p_ss_bray,
                           labels        = LETTERS[1:4],
                           common.legend = TRUE,
                           legend        = "bottom",
                           nrow = 2, ncol = 2)
ggsave(p_corr_panel,
       filename = "results/microbiome/betadiversity/deltabray_vs_deltabp.pdf",
       width = 10, height = 9, device = cairo_pdf)

# ── Correlation summary table ──────────────────────────────────────────────────
cor_summary <- tibble(
    comparison = c("Δ Bray vs Δ MAP",
                   "Δ Bray vs Δ Systolic",
                   "Δ Bray vs Δ Diastolic"),
    n       = nrow(df_corr),
    rho     = c(spear(df_corr$distance, df_corr$delta_map)$estimate,
                spear(df_corr$distance, df_corr$delta_sys)$estimate,
                spear(df_corr$distance, df_corr$delta_dia)$estimate),
    p_value = c(spear(df_corr$distance, df_corr$delta_map)$p.value,
                spear(df_corr$distance, df_corr$delta_sys)$p.value,
                spear(df_corr$distance, df_corr$delta_dia)$p.value)
) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))

print(cor_summary)
write.csv2(cor_summary,
           "results/microbiome/betadiversity/correlation_deltabray_deltabp.csv",
           row.names = FALSE)

message("Δ Bray-Curtis vs Δ BP correlations done.")
