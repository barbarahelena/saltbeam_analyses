# Beta and alpha diversity — BEAM study (placebo group)
# Barbara Verhaar, bjh.verhaar@gmail.com
# Bray-Curtis PCoA across three timepoints: V2 (baseline), V4 (4 weeks), V5 (washout)
# Placebo group (salt capsules) only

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

visit_colors <- c("V2" = "#1F77B4FF", "V4" = "#FF7F0EFF", "V5" = "#2CA02CFF")
visit_labels <- c("V2" = "Baseline", "V4" = "Treatment (4w)", "V5" = "Washout (1w)")

# ── Data ───────────────────────────────────────────────────────────────────────
demo_wide <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Sex, Age, eGFR, Treatment_group)

placebo_ids <- demo_wide$participant_id

mp_raw <- read_tsv("data/processed_data/metaphlan_beam.txt", show_col_types = FALSE)

# Samples × species matrix (full, all participants)
mat_full <- mp_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    column_to_rownames("Tax") %>%
    t() %>%
    as.data.frame()

# Build metadata: parse participant_id and visit from row names
meta <- tibble(sample_id = rownames(mat_full)) %>%
    mutate(
        participant_id = str_remove(sample_id, "_V[0-9]+$"),
        visit          = str_extract(sample_id, "V[0-9]+$")
    ) %>%
    filter(participant_id %in% placebo_ids,
           visit %in% c("V2", "V4", "V5")) %>%
    left_join(demo_wide, by = "participant_id")

# 24h urine sodium = achieved sodium dose (everyone received the same salt load,
# so it mainly reflects compliance). Used as the exposure of a dose-response
# test below, not as a PERMANOVA covariate: adjusting the visit effect for it
# would remove the part of the effect that runs through sodium.
# lab_results$UrineSodium is a concentration (mmol/L); multiplied by the 24h
# urine volume (urinesamples$Volume, mL) to get a total mmol/24h excretion,
# matching SALT-3's ur24_sodium.
beam_labs <- readRDS("data/BEAM/lab_results.RDS") %>%
    left_join(readRDS("data/BEAM/urinesamples.RDS") %>% select(ID, visit, urine_volume = Volume),
              by = c("ID", "visit")) %>%
    transmute(participant_id = ID, visit, ur24_sodium = UrineSodium * urine_volume / 1000)
meta <- meta %>%
    left_join(beam_labs, by = c("participant_id", "visit")) %>%
    mutate(visit = factor(visit, levels = c("V2", "V4", "V5")))

# Paired / repeated-measures PERMANOVAs (permutations restricted within
# participant via strata) only use participants with all compared visits: a
# participant missing a visit has no within-person contrast. n is reported
# as participants, not samples.
complete_participants <- function(m, visits) {
    m %>%
        filter(visit %in% visits) %>%
        group_by(participant_id) %>%
        filter(all(visits %in% visit)) %>%
        ungroup()
}

mat <- mat_full[meta$sample_id, ]

cat(sprintf("Samples: %d  |  Participants: %d\n",
            nrow(mat), n_distinct(meta$participant_id)))
cat("Samples per visit:\n")
print(table(meta$visit))

dir.create("results/2_trials/beam/betadiversity", recursive = TRUE, showWarnings = FALSE)

# ── Bray-Curtis PCoA ──────────────────────────────────────────────────────────
bray   <- vegdist(mat, method = "bray")
pcoord <- pcoa(bray, correction = "cailliez")
ev     <- pcoord$values
expl_var <- if (!is.null(ev$Rel_corr_eig) && !anyNA(ev$Rel_corr_eig[1:2])) {
    ev$Rel_corr_eig * 100
} else {
    ev$Relative_eig * 100
}

# ── PERMANOVA — overall visit effect ──────────────────────────────────────────
set.seed(1234)
perm_all <- adonis2(bray ~ visit, data = meta,
                    strata = meta$participant_id, by = "term")
p_perm   <- perm_all["visit", "Pr(>F)"]
cat(sprintf("\nPERMANOVA — overall visit effect: R2 = %.3f, p = %s\n",
            perm_all["visit", "R2"], fmt_p(p_perm)))

# Pairwise PERMANOVA (V2 vs V4, V2 vs V5, V4 vs V5) — complete pairs only
run_pairwise_perm <- function(vis_a, vis_b) {
    me_sub <- complete_participants(meta, c(vis_a, vis_b)) %>% mutate(visit = droplevels(visit))
    m_sub  <- mat[me_sub$sample_id, ]
    b_sub  <- vegdist(m_sub, method = "bray")
    set.seed(1234)
    res <- adonis2(b_sub ~ visit, data = me_sub,
                   strata = me_sub$participant_id, by = "term")
    tibble(comparison = paste0(vis_a, " vs ", vis_b),
           n_participants = n_distinct(me_sub$participant_id),
           n_samples  = nrow(m_sub),
           R2         = round(res["visit", "R2"], 4),
           p_value    = round(res["visit", "Pr(>F)"], 4))
}

perm_pairs <- bind_rows(
    run_pairwise_perm("V2", "V4"),
    run_pairwise_perm("V2", "V5"),
    run_pairwise_perm("V4", "V5")
)
cat("\nPairwise PERMANOVA:\n")
print(perm_pairs)
write.csv2(perm_pairs,
           "results/2_trials/beam/betadiversity/permanova_pairwise.csv",
           row.names = FALSE)

# ── PCoA data frame ────────────────────────────────────────────────────────────
df_pc <- as.data.frame(pcoord$vectors[, c("Axis.1", "Axis.2")]) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta, by = "sample_id")

# Arrows: V2 → V4 (treatment trajectory)
df_arrows_v2v4 <- df_pc %>%
    filter(visit %in% c("V2", "V4")) %>%
    select(participant_id, visit, Axis.1, Axis.2) %>%
    pivot_wider(names_from = visit, values_from = c(Axis.1, Axis.2),
                names_glue = "{.value}_{visit}") %>%
    filter(!is.na(Axis.1_V2), !is.na(Axis.1_V4))

# Arrows: V4 → V5 (washout trajectory)
df_arrows_v4v5 <- df_pc %>%
    filter(visit %in% c("V4", "V5")) %>%
    select(participant_id, visit, Axis.1, Axis.2) %>%
    pivot_wider(names_from = visit, values_from = c(Axis.1, Axis.2),
                names_glue = "{.value}_{visit}") %>%
    filter(!is.na(Axis.1_V4), !is.na(Axis.1_V5))

# ── PCoA trajectory plot ───────────────────────────────────────────────────────
# Solid arrows: V2 → V4 (treatment effect)
# Dashed arrows: V4 → V5 (washout)
p_pcoa <- ggplot(df_pc, aes(Axis.1, Axis.2, color = visit)) +
    geom_segment(data = df_arrows_v2v4,
                 aes(x = Axis.1_V2, y = Axis.2_V2,
                     xend = Axis.1_V4, yend = Axis.2_V4),
                 arrow = arrow(length = unit(0.13, "cm"), type = "closed"),
                 color = "grey50", alpha = 0.6, linewidth = 0.35,
                 linetype = "solid") +
    geom_segment(data = df_arrows_v4v5,
                 aes(x = Axis.1_V4, y = Axis.2_V4,
                     xend = Axis.1_V5, yend = Axis.2_V5),
                 arrow = arrow(length = unit(0.13, "cm"), type = "closed"),
                 color = "grey65", alpha = 0.5, linewidth = 0.3,
                 linetype = "dashed") +
    stat_ellipse(type = "norm", level = 0.8, linewidth = 0.6, linetype = "dashed") +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_color_manual(values = visit_colors,
                       labels = visit_labels) +
    xlab(paste0("PCo1 (", round(expl_var[1], 1), "%)")) +
    ylab(paste0("PCo2 (", round(expl_var[2], 1), "%)")) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.8,
             label = sprintf("PERMANOVA R² = %.3f, p = %s",
                             perm_all["visit", "R2"], fmt_p(p_perm)),
             size = 3.2, colour = "grey30") +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.5,
             label = "— V2→V4   –– V4→V5",
             size = 2.8, colour = "grey50") +
    labs(color = "Visit",
         title = "Bray-Curtis PCoA — BEAM placebo group") +
    theme_Publication()

ggsave(p_pcoa, filename = "results/2_trials/beam/betadiversity/pcoa_trajectory.pdf",
       width = 6.5, height = 5, device = cairo_pdf)

# ── V2 vs V4 focused analysis (primary treatment comparison) ───────────────────
# Restrict to baseline and treatment visit only, with its own PCoA and PERMANOVA.
meta_v2v4 <- meta %>% filter(visit %in% c("V2", "V4")) %>% mutate(visit = droplevels(visit))
mat_v2v4  <- mat[meta_v2v4$sample_id, ]

bray_v2v4   <- vegdist(mat_v2v4, method = "bray")
pcoord_v2v4 <- pcoa(bray_v2v4, correction = "cailliez")
ev_v2v4     <- pcoord_v2v4$values
expl_v2v4   <- if (!is.null(ev_v2v4$Rel_corr_eig) && !anyNA(ev_v2v4$Rel_corr_eig[1:2])) {
    ev_v2v4$Rel_corr_eig * 100
} else {
    ev_v2v4$Relative_eig * 100
}

set.seed(1234)
perm_v2v4 <- adonis2(bray_v2v4 ~ visit, data = meta_v2v4,
                     strata = meta_v2v4$participant_id, by = "term")
p_v2v4    <- perm_v2v4["visit", "Pr(>F)"]
cat(sprintf("\nPERMANOVA — V2 vs V4 (treatment effect): R2 = %.3f, p = %s\n",
            perm_v2v4["visit", "R2"], fmt_p(p_v2v4)))

# Dose-response: does each participant's own community change V2 -> V4
# (Bray-Curtis between their two samples) scale with their change in 24h urine
# sodium? Complete pairs only; Spearman, as n is small.
dose_v2v4 <- meta_v2v4 %>%
    filter(!is.na(ur24_sodium)) %>%
    complete_participants(c("V2", "V4")) %>%
    arrange(participant_id, visit) %>%
    group_by(participant_id) %>%
    summarise(
        delta_una   = ur24_sodium[visit == "V4"] - ur24_sodium[visit == "V2"],
        bray_within = as.numeric(vegdist(mat_v2v4[sample_id, , drop = FALSE], method = "bray")),
        .groups = "drop"
    )
cor_dose <- cor.test(dose_v2v4$delta_una, dose_v2v4$bray_within, method = "spearman", exact = FALSE)
rho_dose <- unname(cor_dose$estimate)
p_dose   <- cor_dose$p.value
cat(sprintf("Dose-response — within-person Bray-Curtis V2->V4 vs change in 24h urine Na (n=%d participants): rho = %.2f, p = %s\n",
            nrow(dose_v2v4), rho_dose, fmt_p(p_dose)))
write.csv2(dose_v2v4 %>% mutate(rho = round(rho_dose, 3), p_value = round(p_dose, 4)),
           "results/2_trials/beam/betadiversity/doseresponse_braycurtis_urinesodium.csv",
           row.names = FALSE)

p_dose_plot <- ggplot(dose_v2v4, aes(x = delta_una, y = bray_within)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey30",
                fill = "grey70", alpha = 0.3, linewidth = 0.8) +
    geom_point(size = 2.5, colour = "grey30", alpha = 0.85) +
    labs(x = "Change in 24h urine sodium V2 -> V4 (mmol/24h)",
         y = "Within-person Bray-Curtis V2 -> V4",
         title = "Microbiome change vs achieved sodium increase — BEAM placebo",
         subtitle = sprintf("Spearman rho = %.2f, p = %s (n=%d)", rho_dose, fmt_p(p_dose), nrow(dose_v2v4))) +
    theme_Publication()
ggsave(p_dose_plot, filename = "results/2_trials/beam/betadiversity/doseresponse_braycurtis_urinesodium.pdf",
       width = 5.5, height = 5, device = cairo_pdf)

df_pc_v2v4 <- as.data.frame(pcoord_v2v4$vectors[, c("Axis.1", "Axis.2")]) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta_v2v4, by = "sample_id")

df_arr_v2v4 <- df_pc_v2v4 %>%
    select(participant_id, visit, Axis.1, Axis.2) %>%
    pivot_wider(names_from = visit, values_from = c(Axis.1, Axis.2),
                names_glue = "{.value}_{visit}") %>%
    filter(!is.na(Axis.1_V2), !is.na(Axis.1_V4))

p_pcoa_v2v4 <- ggplot(df_pc_v2v4, aes(Axis.1, Axis.2, color = visit)) +
    geom_segment(data = df_arr_v2v4,
                 aes(x = Axis.1_V2, y = Axis.2_V2,
                     xend = Axis.1_V4, yend = Axis.2_V4),
                 arrow = arrow(length = unit(0.14, "cm"), type = "closed"),
                 color = "grey50", alpha = 0.6, linewidth = 0.35) +
    stat_ellipse(type = "norm", level = 0.8, linewidth = 0.6, linetype = "dashed") +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_color_manual(values = visit_colors[c("V2", "V4")],
                       labels = visit_labels[c("V2", "V4")]) +
    xlab(paste0("PCo1 (", round(expl_v2v4[1], 1), "%)")) +
    ylab(paste0("PCo2 (", round(expl_v2v4[2], 1), "%)")) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.8,
             label = sprintf("PERMANOVA R² = %.3f, p = %s",
                             perm_v2v4["visit", "R2"], fmt_p(p_v2v4)),
             size = 3.2, colour = "grey30") +
    labs(color = "Visit",
         title = "Bray-Curtis PCoA — Baseline vs Treatment (V2 vs V4)") +
    theme_Publication()

ggsave(p_pcoa_v2v4, filename = "results/2_trials/beam/betadiversity/pcoa_v2v4.pdf",
       width = 6, height = 5, device = cairo_pdf)

# ── Alpha diversity — Shannon ──────────────────────────────────────────────────
shannon <- vegan::diversity(mat, index = "shannon")

df_shan <- tibble(sample_id = names(shannon), shannon = as.numeric(shannon)) %>%
    left_join(meta, by = "sample_id")

# LMM: visit effect on Shannon (reference = V2)
fit_shan <- lmer(shannon ~ visit + (1 | participant_id), data = df_shan)
coef_shan <- summary(fit_shan)$coefficients
p_shan_v4 <- coef_shan["visitV4", 5]
p_shan_v5 <- coef_shan["visitV5", 5]

cat(sprintf("\nShannon LMM — V4 vs V2: p = %s | V5 vs V2: p = %s\n",
            fmt_p(p_shan_v4), fmt_p(p_shan_v5)))

p_shannon <- ggplot(df_shan, aes(x = visit, y = shannon)) +
    geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                 width = 0.5, color = "grey30") +
    geom_line(aes(group = participant_id), color = "grey50",
              alpha = 0.5, linewidth = 0.4) +
    geom_point(aes(color = visit), alpha = 0.8, size = 1.8) +
    scale_fill_manual(values = visit_colors) +
    scale_color_manual(values = visit_colors) +
    scale_x_discrete(labels = visit_labels) +
    theme_Publication() +
    theme(legend.position = "none") +
    labs(x = "", y = "Shannon index",
         title = "Shannon alpha diversity — BEAM placebo",
         subtitle = paste0("V4 vs V2: p = ", fmt_p(p_shan_v4),
                           "  |  V5 vs V2: p = ", fmt_p(p_shan_v5)))

ggsave(p_shannon,
       filename = "results/2_trials/beam/betadiversity/shannon_diversity.pdf",
       width = 5, height = 5)

shan_summary <- df_shan %>%
    group_by(visit) %>%
    summarise(n    = n(),
              mean = round(mean(shannon), 4),
              sd   = round(sd(shannon), 4),
              .groups = "drop")
print(shan_summary)
write.csv2(shan_summary,
           "results/2_trials/beam/betadiversity/shannon_summary.csv",
           row.names = FALSE)

message("Alpha diversity done.")

# ── Pairwise Bray-Curtis distances within participants ─────────────────────────
# Extract within-person distances for all 3 visit pairs.
# Quantifies how much the microbiome changed between each pair of timepoints.
braymat <- as.matrix(bray)

get_within_pair <- function(vis_a, vis_b) {
    ids_a <- meta$sample_id[meta$visit == vis_a]
    ids_b <- meta$sample_id[meta$visit == vis_b]
    pids  <- intersect(
        str_remove(ids_a, paste0("_", vis_a, "$")),
        str_remove(ids_b, paste0("_", vis_b, "$"))
    )

    lapply(pids, function(pid) {
        sa <- paste0(pid, "_", vis_a)
        sb <- paste0(pid, "_", vis_b)
        if (!sa %in% rownames(braymat) || !sb %in% rownames(braymat)) return(NULL)
        tibble(participant_id = pid,
               comparison     = paste0(vis_a, " → ", vis_b),
               vis_from       = vis_a,
               vis_to         = vis_b,
               distance       = braymat[sa, sb])
    }) %>% bind_rows()
}

delta_bray <- bind_rows(
    get_within_pair("V2", "V4"),
    get_within_pair("V2", "V5"),
    get_within_pair("V4", "V5")
) %>%
    mutate(comparison = factor(comparison,
                               levels = c("V2 → V4", "V2 → V5", "V4 → V5")))

cat(sprintf("\nPairwise Bray-Curtis distances:\n"))
print(delta_bray %>%
    group_by(comparison) %>%
    summarise(n    = n(),
              mean = round(mean(distance), 3),
              sd   = round(sd(distance), 3),
              .groups = "drop"))

write.csv2(delta_bray,
           "results/2_trials/beam/betadiversity/braydistance_pairwise.csv",
           row.names = FALSE)

saveRDS(delta_bray, "data/processed_data/braydistance_beam_pairwise.rds")

# Friedman test: do distances differ across the 3 comparisons?
dist_wide <- delta_bray %>%
    pivot_wider(id_cols = participant_id,
                names_from = comparison,
                values_from = distance)
if (nrow(dist_wide) >= 5 && ncol(dist_wide) >= 4) {
    dist_mat <- as.matrix(dist_wide[, -1])
    ft <- friedman.test(dist_mat)
    cat(sprintf("\nFriedman test across 3 pairwise distances: p = %.4f\n", ft$p.value))
}

# Pairwise Wilcoxon (V2-V4 vs V2-V5, etc.)
comps <- list(
    c("V2 → V4", "V2 → V5"),
    c("V2 → V4", "V4 → V5"),
    c("V2 → V5", "V4 → V5")
)
wt_results <- lapply(comps, function(pair) {
    d1 <- delta_bray$distance[delta_bray$comparison == pair[1]]
    d2 <- delta_bray$distance[delta_bray$comparison == pair[2]]
    wt <- wilcox.test(d1, d2, exact = FALSE, paired = FALSE)
    tibble(comparison = paste(pair[1], "vs", pair[2]),
           n1 = length(d1), n2 = length(d2),
           p_value = round(wt$p.value, 4))
}) %>% bind_rows()

cat("\nWilcoxon pairwise comparisons of Bray-Curtis distances:\n")
print(wt_results)
write.csv2(wt_results,
           "results/2_trials/beam/betadiversity/braydistance_wilcoxon.csv",
           row.names = FALSE)

# Boxplot: within-person distances by comparison
dist_colors <- c("V2 → V4" = "#FF7F0EFF",
                 "V2 → V5" = "#2CA02CFF",
                 "V4 → V5" = "#9467BDFF")

p_delta_bray <- ggplot(delta_bray,
                        aes(x = comparison, y = distance, fill = comparison)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.5, color = "grey30") +
    geom_jitter(aes(color = comparison), width = 0.15, size = 2.2, alpha = 0.75) +
    geom_line(aes(group = participant_id), color = "grey60",
              alpha = 0.4, linewidth = 0.35) +
    scale_fill_manual(values  = dist_colors) +
    scale_color_manual(values = dist_colors) +
    labs(x = "", y = "Bray-Curtis distance",
         title = "Within-person microbiome change — BEAM placebo") +
    theme_Publication() +
    theme(legend.position = "none")

ggsave(p_delta_bray,
       filename = "results/2_trials/beam/betadiversity/delta_braycurtis.pdf",
       width = 6, height = 5, device = cairo_pdf)

message("Delta Bray-Curtis done.")

# ── PERMANOVA summary table ────────────────────────────────────────────────────
perm_summary <- tibble(
    group     = c("All visits (overall)", perm_pairs$comparison),
    n_participants = c(n_distinct(meta$participant_id), perm_pairs$n_participants),
    n_samples = c(nrow(mat), perm_pairs$n_samples),
    R2        = c(round(perm_all["visit", "R2"], 4), perm_pairs$R2),
    p_value   = c(round(p_perm, 4), perm_pairs$p_value)
)
print(perm_summary)
write.csv2(perm_summary,
           "results/2_trials/beam/betadiversity/permanova_summary.csv",
           row.names = FALSE)

message("Done. Plots and tables written to results/2_trials/beam/betadiversity/")
