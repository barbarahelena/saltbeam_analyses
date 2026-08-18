# LinDA differential abundance for HUMAnN metabolic pathways — BEAM study (placebo group)
# Barbara Verhaar, bjh.verhaar@gmail.com
# Placebo group only: V2 (baseline) vs V4 (4 weeks salt loading)
# Uses MicrobiomeStat::linda(), reference = V2. Mirrors the structure of
# 4a_linda_microbes_beam.R (species-level LinDA) applied to pathway abundance.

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

visit_colors <- c("V2" = "#1F77B4FF", "V4" = "#FF7F0EFF")
visit_labels <- c("V2" = "Baseline", "V4" = "Treatment\n(4w)")

truncate_label <- function(x, n = 40) {
    ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

# ══════════════════════════════════════════════════════════════════════════════
# DATA
# ══════════════════════════════════════════════════════════════════════════════

demo_wide <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Sex, Age, eGFR, Treatment_group)

placebo_ids <- demo_wide$participant_id
cat(sprintf("Placebo participants: %d\n", length(placebo_ids)))

# ── HUMAnN pathway table ─────────────────────────────────────────────────────
# Keep only pathway-level (unstratified) rows; drop UNMAPPED/UNINTEGRATED.
pw_raw <- read_tsv("data/processed_data/humann_beam.txt", show_col_types = FALSE)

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

mp_long <- pw_species %>%
    mutate(
        participant_id = str_remove(sample_id, "_V[0-9]+$"),
        visit          = str_extract(sample_id, "V[0-9]+$")
    )

df_all <- mp_long %>%
    filter(participant_id %in% placebo_ids, visit %in% c("V2", "V4")) %>%
    left_join(demo_wide, by = "participant_id") %>%
    mutate(visit = factor(visit, levels = c("V2", "V4")))

cat(sprintf("Samples: %d  |  Participants: %d\n",
            nrow(df_all), n_distinct(df_all$participant_id)))
print(table(df_all$visit))

# ── Join compliance covariates ─────────────────────────────────────────────────
# Baseline (V2) dietary sodium intake is joined as a fixed per-participant value,
# not the visit-level measurement — sodium intake at V4 is a downstream effect of
# the salt-loading intervention itself, so conditioning on it there would adjust
# away part of the very visit effect being tested (mediator adjustment).
beam_baseline_sodium <- readRDS("data/BEAM/diet_summary.RDS") %>%
    filter(visit == "V2") %>%
    transmute(participant_id = ID, baseline_sodium = Sodium)
df_all <- df_all %>% left_join(beam_baseline_sodium, by = "participant_id")

beam_intv <- readRDS("data/BEAM/intervention.RDS") %>%
    rename(participant_id = ID) %>%
    select(participant_id, noncompliant_days = Total_NonCompliantDays)
df_all <- df_all %>% left_join(beam_intv, by = "participant_id")

cat(sprintf("Baseline dietary sodium available: %d / %d samples\n",
            sum(!is.na(df_all$baseline_sodium)), nrow(df_all)))
cat(sprintf("noncompliant_days available: %d / %d samples\n",
            sum(!is.na(df_all$noncompliant_days)), nrow(df_all)))

# ── Join urine sodium covariate ─────────────────────────────────────────────────
# Visit-level 24h urine sodium — see scripts/1_beamstudy/4a_linda_microbes_beam.R
# for the mediator-adjustment caveat this carries (used anyway so the two
# studies' adjusted models are directly comparable).
beam_urine_sodium <- readRDS("data/BEAM/lab_results.RDS") %>%
    filter(visit %in% c("V2", "V4")) %>%
    transmute(participant_id = ID, visit = factor(visit, levels = c("V2", "V4")),
              UrineSodium)
df_all <- df_all %>% left_join(beam_urine_sodium, by = c("participant_id", "visit"))

cat(sprintf("UrineSodium available: %d / %d samples\n",
            sum(!is.na(df_all$UrineSodium)), nrow(df_all)))

dir.create("results/microbiome/linda_pathways_beam", recursive = TRUE, showWarnings = FALSE)

# ── Proportion matrix ────────────────────────────────────────────────────────
# Unlike MetaPhlAn relative abundances (already percentages summing to ~100
# per sample), these HUMAnN pathway values don't sum to a fixed total per
# sample (checked: per-sample sums range from ~130 to ~15000) — so each
# sample is explicitly renormalized to proportions (summing to 1) here,
# both for LinDA's feature.dat.type = "proportion" and for the CLR matrix
# below.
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
# for the visitV4 term. Thresholds matched to the SALT-3 pathway LinDA script
# so both studies' main models test a comparable pathway set — needed for the
# per-pathway meta-analysis in scripts/3_saltbeam/1b_linda_pathways_metaanalysis.R.
prev_filter       <- 0.20    # keep pathways detected in >=20% of samples
mean_abund_filter <- 0.0005  # keep pathways with mean relative abundance >=0.05%

run_linda <- function(df, formula_str, covars = character(0)) {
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

    fit$output[["visitV4"]] %>%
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
# MAIN LinDA — ~ visit + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

cat("\nRunning LinDA — V4 vs V2...\n")
res_all <- run_linda(df_all, "~ visit + (1 | participant_id)")
write.csv2(res_all, "results/microbiome/linda_pathways_beam/linda_results_V4_vs_V2.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_V4_vs_V2.csv — %d pathways, %d significant (p<0.05)\n",
            nrow(res_all), sum(res_all$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# BASELINE-SODIUM-ADJUSTED LinDA — ~ visit + baseline_sodium + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

df_baseline <- df_all %>% filter(!is.na(baseline_sodium))
cat(sprintf("\nSamples for baseline sodium model: %d\n", nrow(df_baseline)))
res_baseline <- run_linda(df_baseline, "~ visit + baseline_sodium + (1 | participant_id)", "baseline_sodium")
write.csv2(res_baseline, "results/microbiome/linda_pathways_beam/linda_results_adj_baseline_sodium.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_adj_baseline_sodium.csv — %d significant\n", sum(res_baseline$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# COMPLIANCE-ADJUSTED LinDA — ~ visit + noncompliant_days + (1|participant_id)
# ══════════════════════════════════════════════════════════════════════════════

df_compl <- df_all %>% filter(!is.na(noncompliant_days))
cat(sprintf("\nSamples for noncompliance model: %d\n", nrow(df_compl)))
res_compl <- run_linda(df_compl, "~ visit + noncompliant_days + (1 | participant_id)", "noncompliant_days")
write.csv2(res_compl, "results/microbiome/linda_pathways_beam/linda_results_adj_noncompliance.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_adj_noncompliance.csv — %d significant\n", sum(res_compl$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# URINE-SODIUM-ADJUSTED LinDA — ~ visit + UrineSodium + (1|participant_id)
# Comparable to SALT-3's linda_results_adj_urine.csv — feeds the adjusted
# meta-analysis in scripts/3_saltbeam/1b_linda_pathways_metaanalysis.R.
# ══════════════════════════════════════════════════════════════════════════════

df_urso <- df_all %>% filter(!is.na(UrineSodium))
cat(sprintf("\nSamples for urine sodium model: %d\n", nrow(df_urso)))
res_urso <- run_linda(df_urso, "~ visit + UrineSodium + (1 | participant_id)", "UrineSodium")
write.csv2(res_urso, "results/microbiome/linda_pathways_beam/linda_results_adj_urinesodium.csv", row.names = FALSE)
cat(sprintf("Saved linda_results_adj_urinesodium.csv — %d significant\n", sum(res_urso$pval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# PLOTS
# ══════════════════════════════════════════════════════════════════════════════

make_plot_paired <- function(pw, desc, df, pval, qval) {
    df$y <- df[[pw]]
    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(colour = "grey30", alpha = 0.8, size = 1.5) +
        scale_fill_manual(values = visit_colors) +
        scale_x_discrete(labels = visit_labels) +
        theme_Publication() +
        theme(legend.position = "none",
              plot.title = element_text(size = rel(0.6), face = "bold", hjust = 0.5)) +
        labs(x = "", y = "CLR abundance",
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

v4_up   <- res_all %>% filter(pval < 0.05, log2FC > 0) %>% arrange(pval)
v4_down <- res_all %>% filter(pval < 0.05, log2FC < 0) %>% arrange(pval)
cat(sprintf("\nV4 vs V2 — increased: %d, decreased: %d\n", nrow(v4_up), nrow(v4_down)))
save_plots(v4_up,   df_clr, "results/microbiome/linda_pathways_beam/linda_plots_V4_increased.pdf")
save_plots(v4_down, df_clr, "results/microbiome/linda_pathways_beam/linda_plots_V4_decreased.pdf")

message("All done.")
