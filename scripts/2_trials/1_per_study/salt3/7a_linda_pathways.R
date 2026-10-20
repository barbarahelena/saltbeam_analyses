# LinDA differential abundance for HUMAnN metabolic pathways — SALT-3
# Barbara Verhaar, bjh.verhaar@gmail.com
# Tests change in pathway abundance from LSD to HSD using MicrobiomeStat::linda(),
# which fits models on centered-log-ratio data and bias-corrects for compositionality.
# Mirrors the structure of 4a_linda_microbes.R (species-level LinDA) applied to
# pathway abundance. Main model is unadjusted (~ visit + (1|participant_id)), run
# on three population subsets: (1) all participants, (2) eGFR >=60 ml/min, (3) eGFR
# <60 ml/min. eGFR grouping is based on screening (baseline) eGFR — fixed per
# participant. A urine-sodium-adjusted sensitivity analysis is run on all
# participants only. Kept structure matched to
# scripts/2_trials/1_per_study/beam/7a_linda_pathways_beam.R so the two studies' primary results
# are directly comparable in the meta-analysis
# (scripts/2_trials/2_composition/1b_linda_pathways_metaanalysis.R).

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(MicrobiomeStat)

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

truncate_label <- function(x, n = 40) {
    ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

# ── Demographics ───────────────────────────────────────────────────────────────
# Screening eGFR — fixed baseline kidney-function group per participant
egfr_baseline <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit == "screening") %>%
    select(participant_id, eGFR)

demo <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit %in% c("HSD", "LSD"), !is.na(sample_id)) %>%
    left_join(egfr_baseline, by = "participant_id") %>%
    mutate(
        egfr_group = case_when(
            eGFR >= 60 ~ "≥60 ml/min",
            eGFR <  60 ~ "<60 ml/min"
        ) %>% factor(levels = c("≥60 ml/min", "<60 ml/min")),
        visit = factor(visit, levels = c("LSD", "HSD"))
    )

# ── HUMAnN pathway table ─────────────────────────────────────────────────────
# Keep only pathway-level (unstratified) rows; drop UNMAPPED/UNINTEGRATED.
pw_raw <- read_tsv("data/processed_data/humann_salt.txt", show_col_types = FALSE)

pw_clean <- pw_raw %>%
    filter(!grepl("\\|", Pathway), !Pathway %in% c("UNMAPPED", "UNINTEGRATED"))

pathway_lookup <- tibble(
    pathway_id  = sub(":.*", "", pw_clean$Pathway) %>% trimws(),
    description = sub("^[^:]+:\\s*", "", pw_clean$Pathway) %>% trimws()
)
pathway_cols <- pathway_lookup$pathway_id
cat(sprintf("Pathways after removing stratified/UNMAPPED/UNINTEGRATED rows: %d\n", length(pathway_cols)))

pw_species <- pw_clean %>%
    mutate(pathway_id = sub(":.*", "", Pathway) %>% trimws()) %>%
    select(-Pathway) %>%
    pivot_longer(-pathway_id, names_to = "sample_id", values_to = "Abundance") %>%
    pivot_wider(names_from = pathway_id, values_from = Abundance, values_fill = 0)

# ── Join and restrict to paired samples ───────────────────────────────────────
df_all <- demo %>%
    inner_join(pw_species, by = "sample_id") %>%
    group_by(participant_id) %>%
    filter(n_distinct(visit) == 2) %>%
    ungroup()

cat(sprintf("Participants with paired HSD/LSD pathway samples: %d\n",
            n_distinct(df_all$participant_id)))
print(table(unique(df_all[, c("participant_id", "egfr_group")])$egfr_group))

# ── Join 24h urine sodium (achieved sodium dose) ───────────────────────────────
# Exposure of the dose-response model below, not a covariate of the diet
# model (see scripts/2_trials/1_per_study/salt3/4a_linda_microbes.R).
labs <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit %in% c("HSD", "LSD")) %>%
    select(sample_id, ur24_sodium)

df_all <- df_all %>% left_join(labs, by = "sample_id")

cat(sprintf("Urine sodium available: %d / %d\n",
            sum(!is.na(df_all$ur24_sodium)), nrow(df_all)))

# na_within = within-person deviation of 24h urine sodium, per 100 mmol/24h;
# only defined for participants with urine sodium at both diets.
df_all <- df_all %>%
    group_by(participant_id) %>%
    mutate(na_within = if (sum(!is.na(ur24_sodium)) == 2)
               (ur24_sodium - mean(ur24_sodium)) / 100 else NA_real_) %>%
    ungroup()

dir.create("results/2_trials/salt3/linda_pathways", recursive = TRUE, showWarnings = FALSE)

# ── Proportion matrix ────────────────────────────────────────────────────────
# Unlike MetaPhlAn relative abundances (already percentages summing to ~100
# per sample), these HUMAnN pathway values don't sum to a fixed total per
# sample — so each sample is explicitly renormalized to proportions (summing
# to 1) here, both for LinDA's feature.dat.type = "proportion" and for the
# CLR matrix below.
all_pathway_cols <- pathway_cols
prop_mat <- as.matrix(pw_species[, all_pathway_cols])
prop_mat <- prop_mat / rowSums(prop_mat)
pw_prop  <- bind_cols(pw_species["sample_id"], as_tibble(prop_mat))

df_all <- df_all %>%
    select(-all_of(all_pathway_cols)) %>%
    left_join(pw_prop, by = "sample_id")

# ── CLR-transform (visualization only) ─────────────────────────────────────────
# Centered log-ratio on the full pathway composition. LinDA itself models the
# log2-ratio internally on the raw proportions passed in below — this CLR
# matrix is only used for the boxplots.
# Per-pathway pseudocount: half that pathway's own smallest observed
# non-zero proportion, rather than one constant shared across pathways of
# very different typical abundance.
clr_pseudo <- apply(prop_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
clr_pseudo[is.na(clr_pseudo)] <- min(clr_pseudo, na.rm = TRUE)

clr_log_mat <- log2(sweep(prop_mat, 2, clr_pseudo, "+"))
clr_mat     <- clr_log_mat - rowMeans(clr_log_mat)
colnames(clr_mat) <- all_pathway_cols

pw_clr <- bind_cols(pw_species["sample_id"], as_tibble(clr_mat))

df_clr <- df_all %>%
    select(-all_of(all_pathway_cols)) %>%
    left_join(pw_clr, by = "sample_id")

# ── LinDA helper ────────────────────────────────────────────────────────────────
# Builds feature.dat (pathways x samples, proportions) / meta.dat (samples x
# covariates) from a long df, runs linda(), and returns a tidy results tibble
# for the visitHSD term.
prev_filter       <- 0.20    # keep pathways detected in >=20% of samples
mean_abund_filter <- 0.0005  # keep pathways with mean relative abundance >=0.05%

run_linda <- function(df, formula_str, covars = character(0), term = "visitHSD") {
    feature_dat <- df %>%
        select(sample_id, all_of(pathway_cols)) %>%
        column_to_rownames("sample_id") %>%
        as.matrix() %>%
        t()

    meta_dat <- df %>%
        select(sample_id, visit, participant_id, all_of(covars)) %>%
        column_to_rownames("sample_id")
    meta_dat <- meta_dat[colnames(feature_dat), , drop = FALSE]

    fit <- linda(
        feature.dat        = feature_dat,
        meta.dat            = meta_dat,
        formula             = formula_str,
        feature.dat.type    = "proportion",
        prev.filter         = prev_filter,
        mean.abund.filter   = mean_abund_filter,
        p.adj.method        = "BH",
        alpha               = 0.05
    )

    fit$output[[term]] %>%
        rownames_to_column("pathway_id") %>%
        as_tibble() %>%
        left_join(pathway_lookup, by = "pathway_id") %>%
        transmute(
            pathway_id,
            description,
            log2FC  = round(log2FoldChange, 4),
            lfcSE   = round(lfcSE, 4),
            stat    = round(stat, 4),
            pval    = round(pvalue, 5),
            qval    = round(padj, 5),
            sig     = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                                 pval < 0.05 ~ "*", TRUE ~ "")
        ) %>%
        arrange(pval)
}

# ══════════════════════════════════════════════════════════════════════════════
# LinDA — ALL PARTICIPANTS
# Model: ~ visit + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LinDA — all participants...\n")
res_all <- run_linda(df_all, "~ visit + (1 | participant_id)")
write.csv2(res_all, "results/2_trials/salt3/linda_pathways/linda_results_all.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_all.csv — %d pathways, %d significant (p<0.05)\n",
            nrow(res_all), sum(res_all$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# LinDA — eGFR ≥60 ml/min ONLY
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LinDA — eGFR ≥60 ml/min...\n")
df_ge60 <- df_all %>% filter(egfr_group == "≥60 ml/min")
res_ge60 <- run_linda(df_ge60, "~ visit + (1 | participant_id)")
write.csv2(res_ge60, "results/2_trials/salt3/linda_pathways/linda_results_egfr_ge60.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_egfr_ge60.csv — %d pathways, %d significant\n",
            nrow(res_ge60), sum(res_ge60$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# LinDA — eGFR <60 ml/min ONLY
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LinDA — eGFR <60 ml/min...\n")
df_lt60 <- df_all %>% filter(egfr_group == "<60 ml/min")
res_lt60 <- run_linda(df_lt60, "~ visit + (1 | participant_id)")
write.csv2(res_lt60, "results/2_trials/salt3/linda_pathways/linda_results_egfr_lt60.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_egfr_lt60.csv — %d pathways, %d significant\n",
            nrow(res_lt60), sum(res_lt60$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# DOSE-RESPONSE LinDA — ~ visit + na_within + (1|participant_id)
# Key term: na_within (log2FC per 100 mmol/24h within-person change in urine
# sodium). Complete pairs only. Same model as BEAM — feeds the dose-response
# meta-analysis in scripts/2_trials/2_composition/1b_linda_pathways_metaanalysis.R.
# ══════════════════════════════════════════════════════════════════════════════

df_dose <- df_all %>% filter(!is.na(na_within))
cat(sprintf("\nParticipants in dose-response model: %d\n", n_distinct(df_dose$participant_id)))
res_dose <- run_linda(df_dose, "~ visit + na_within + (1 | participant_id)", "na_within",
                      term = "na_within")
write.csv2(res_dose, "results/2_trials/salt3/linda_pathways/linda_results_doseresponse_urinesodium.csv",
           row.names = FALSE)
cat(sprintf("Saved linda_results_doseresponse_urinesodium.csv — %d significant\n",
            sum(res_dose$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# PLOTS (CLR abundance, for visualization only — see note above)
# ══════════════════════════════════════════════════════════════════════════════

make_plot_paired <- function(pw, desc, df, pval, qval) {
    df$y <- df[[pw]]
    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(colour = "grey30", alpha = 0.8, size = 1.5) +
        scale_fill_d3() +
        scale_x_discrete(labels = c("LSD" = "Low-salt", "HSD" = "High-salt")) +
        theme_Publication() +
        theme(legend.position = "none",
              plot.title = element_text(size = rel(0.6), face = "bold", hjust = 0.5)) +
        labs(x = "Diet", y = "CLR abundance",
             title    = truncate_label(desc),
             subtitle = paste0("p = ", formatC(pval, digits = 3, format = "g")))
}

save_plots <- function(res_sub, df_sub, filename) {
    if (nrow(res_sub) == 0) {
        message("  No pathways — skipping ", basename(filename))
        return(invisible(NULL))
    }
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_paired(res_sub$pathway_id[i], res_sub$description[i],
                         df_sub, res_sub$pval[i], res_sub$qval[i]))
    n  <- length(plist)
    nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("  Saved %d plots — %s", n, basename(filename)))
}

# All participants
all_up   <- res_all %>% filter(pval < 0.05, log2FC > 0) %>% arrange(pval)
all_down <- res_all %>% filter(pval < 0.05, log2FC < 0) %>% arrange(pval)
cat(sprintf("\nAll — increased: %d, decreased: %d\n", nrow(all_up), nrow(all_down)))
save_plots(all_up,   df_clr, "results/2_trials/salt3/linda_pathways/linda_plots_all_increased.pdf")
save_plots(all_down, df_clr, "results/2_trials/salt3/linda_pathways/linda_plots_all_decreased.pdf")

# eGFR ≥60 ml/min
df_ge60_clr <- df_clr %>% filter(egfr_group == "≥60 ml/min")
ge60_up   <- res_ge60 %>% filter(pval < 0.05, log2FC > 0) %>% arrange(pval)
ge60_down <- res_ge60 %>% filter(pval < 0.05, log2FC < 0) %>% arrange(pval)
cat(sprintf("eGFR ≥60 ml/min — increased: %d, decreased: %d\n", nrow(ge60_up), nrow(ge60_down)))
save_plots(ge60_up,   df_ge60_clr, "results/2_trials/salt3/linda_pathways/linda_plots_egfr_ge60_increased.pdf")
save_plots(ge60_down, df_ge60_clr, "results/2_trials/salt3/linda_pathways/linda_plots_egfr_ge60_decreased.pdf")

# eGFR <60 ml/min
df_lt60_clr <- df_clr %>% filter(egfr_group == "<60 ml/min")
lt60_up   <- res_lt60 %>% filter(pval < 0.05, log2FC > 0) %>% arrange(pval)
lt60_down <- res_lt60 %>% filter(pval < 0.05, log2FC < 0) %>% arrange(pval)
cat(sprintf("eGFR <60 ml/min — increased: %d, decreased: %d\n", nrow(lt60_up), nrow(lt60_down)))
save_plots(lt60_up,   df_lt60_clr, "results/2_trials/salt3/linda_pathways/linda_plots_egfr_lt60_increased.pdf")
save_plots(lt60_down, df_lt60_clr, "results/2_trials/salt3/linda_pathways/linda_plots_egfr_lt60_decreased.pdf")

message("All done.")