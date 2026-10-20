# Two-stage random-effects meta-analysis of the per-study LinDA results
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Combines the independently-run LinDA differential abundance results from
# BEAM (placebo, V4 vs V2) and SALT-3 (all participants, HSD vs LSD) via
# metafor::rma() per species. Two-stage (rather than one pooled LinDA call
# across both studies) because LinDA's bias correction is computed within
# each study's own feature matrix — pooling raw feature tables across
# studies would conflate two different compositional bias corrections.
# Both studies harmonise salt condition the same way (BEAM V2/SALT3 LSD =
# low, BEAM V4/SALT3 HSD = high), so log2FC signs are directly comparable
# with no flipping needed.
#
# Two parallel analyses, both produced by run_meta_analysis() below:
#   PRIMARY    — each study's unadjusted main model (~ visit + (1|participant_id))
#   DOSE-RESPONSE — each study's dose-response model
#                (~ visit + na_within + (1|participant_id)), na_within = within-
#                person deviation of 24h urine sodium per 100 mmol/24h: does a
#                larger achieved sodium increase (compliance) go with a larger
#                change, beyond the average low -> high effect? Same units in
#                both studies, so slopes are directly comparable. Replaces the
#                former urine-sodium *adjusted* sensitivity analysis, which
#                removed the part of the salt effect that runs through sodium.
#                Produced by scripts/2_trials/1_per_study/beam/4a_linda_microbes_beam.R and
#                scripts/2_trials/1_per_study/salt3/4a_linda_microbes.R respectively.
#
# Only species that survive BOTH studies' prevalence/abundance filters (now
# matched: 20% prevalence, 0.05% mean abundance in both scripts) have an
# effect estimate from each study and can be meta-analyzed; species filtered
# out in one study, or missing the adjustment covariates, are dropped from
# the relevant analysis.

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(metafor)

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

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
            legend.position  = "right",
            legend.key.size  = unit(0.4, "cm"),
            legend.spacing   = unit(0, "cm"),
            plot.margin      = unit(c(10, 5, 5, 5), "mm"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

dir.create("results/2_trials/combined/combined", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# PER-SPECIES RANDOM-EFFECTS META-ANALYSIS (metafor::rma, REML)
# ══════════════════════════════════════════════════════════════════════════════

meta_one <- function(log2FC_beam, lfcSE_beam, log2FC_salt3, lfcSE_salt3) {
    fit <- tryCatch(
        rma(yi = c(log2FC_beam, log2FC_salt3),
            sei = c(lfcSE_beam, lfcSE_salt3),
            method = "REML"),
        error = function(e) NULL
    )
    if (is.null(fit)) {
        return(tibble(pooled_log2FC = NA, pooled_se = NA, ci_low = NA, ci_high = NA,
                       pval = NA, tau2 = NA, I2 = NA, QEp = NA))
    }
    tibble(
        pooled_log2FC = round(as.numeric(fit$b), 4),
        pooled_se     = round(fit$se, 4),
        ci_low        = round(fit$ci.lb, 4),
        ci_high       = round(fit$ci.ub, 4),
        pval          = fit$pval,
        tau2          = round(fit$tau2, 4),
        I2            = round(fit$I2, 1),
        QEp           = round(fit$QEp, 4)
    )
}

# ── Load a pair of per-study CSVs, meta-analyze, and save CSV + forest plots ───
run_meta_analysis <- function(beam_file, salt3_file, out_csv, out_pdf_detail, out_pdf_summary, label,
                              effect_label = "low -> high salt") {
    beam  <- read_csv2(beam_file, show_col_types = FALSE) %>%
        select(species, Tax, log2FC, lfcSE, pval) %>%
        rename_with(~ paste0(.x, "_beam"), c(log2FC, lfcSE, pval))

    salt3 <- read_csv2(salt3_file, show_col_types = FALSE) %>%
        select(species, log2FC, lfcSE, pval) %>%
        rename_with(~ paste0(.x, "_salt3"), c(log2FC, lfcSE, pval))

    df_meta <- inner_join(beam, salt3, by = "species")
    cat(sprintf("\n[%s] Species in BEAM: %d | SALT-3: %d | overlap (meta-analyzed): %d\n",
                label, nrow(beam), nrow(salt3), nrow(df_meta)))

    res_meta <- df_meta %>%
        rowwise() %>%
        mutate(meta_one(log2FC_beam, lfcSE_beam, log2FC_salt3, lfcSE_salt3)) %>%
        ungroup() %>%
        filter(!is.na(pval)) %>%
        mutate(
            qval = p.adjust(pval, method = "BH"),
            sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                              pval < 0.05 ~ "*", TRUE ~ "")
        ) %>%
        arrange(pval) %>%
        select(species, Tax, log2FC_beam, lfcSE_beam, pval_beam,
               log2FC_salt3, lfcSE_salt3, pval_salt3,
               pooled_log2FC, pooled_se, ci_low, ci_high, pval, qval, sig,
               tau2, I2, QEp)

    write.csv2(res_meta, out_csv, row.names = FALSE)
    cat(sprintf("Saved %s — %d species meta-analyzed, %d significant (p<0.05), %d (q<0.05)\n",
                basename(out_csv), nrow(res_meta), sum(res_meta$pval < 0.05), sum(res_meta$qval < 0.05)))
    cat(sprintf("Species with I2 > 50%% (moderate/high heterogeneity): %d\n",
                sum(res_meta$I2 > 50, na.rm = TRUE)))

    res_sig <- res_meta %>%
        filter(pval < 0.05) %>%
        mutate(sig_q = qval < 0.05)

    # Detailed forest plots — one page per significant species, showing each
    # study's individual estimate plus the pooled REML diamond.
    cat(sprintf("Drawing detailed forest plots for %d significant species...\n", nrow(res_sig)))
    if (nrow(res_sig) > 0) {
        pdf(out_pdf_detail, width = 7, height = 4)
        for (i in seq_len(nrow(res_sig))) {
            r <- res_sig[i, ]
            fit <- rma(yi = c(r$log2FC_beam, r$log2FC_salt3),
                       sei = c(r$lfcSE_beam, r$lfcSE_salt3),
                       method = "REML")
            forest(fit,
                   slab = c("BEAM (V4 vs V2)", "SALT-3 (HSD vs LSD)"),
                   xlab = sprintf("log2 fold change (%s)", effect_label),
                   header = "Study",
                   mlab = sprintf("Pooled (REML)  I² = %.0f%%", r$I2))
            title(main = sprintf("%s  (p = %.4f)", r$Tax, r$pval),
                  cex.main = 0.9)
        }
        dev.off()
        cat(sprintf("  Saved %d forest plots — %s\n", nrow(res_sig), basename(out_pdf_detail)))
    } else {
        message("  No significant species — skipping detailed forest plots")
    }

    # Single combined forest plot — pooled REML estimate per species (no
    # per-study breakdown), ordered by effect size. Point shape encodes
    # significance after BH correction (closed = q<0.05, open = q>=0.05).
    res_sig_ord <- res_sig %>%
        arrange(pooled_log2FC) %>%
        mutate(Tax = factor(Tax, levels = Tax))

    cat(sprintf("Drawing combined summary forest plot for %d significant species...\n", nrow(res_sig_ord)))
    if (nrow(res_sig_ord) > 0) {
        p_forest <- ggplot(res_sig_ord, aes(x = pooled_log2FC, y = Tax)) +
            geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
            geom_segment(aes(x = ci_low, xend = ci_high, yend = Tax),
                         colour = "grey40", linewidth = 0.5) +
            geom_point(aes(shape = sig_q), size = 2.5, colour = "black") +
            scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                                labels = c(`TRUE` = "q < 0.05", `FALSE` = "q ≥ 0.05"),
                                name = "BH-adjusted\nsignificance") +
            labs(x = sprintf("Pooled log2 fold change (REML, %s)", effect_label), y = "",
                 title = sprintf("%s meta-analysis — species with p < 0.05", label)) +
            theme_Publication() +
            theme(axis.text.y = element_text(face = "italic"))

        height <- max(3, 0.3 * nrow(res_sig_ord) + 1.5)
        ggsave(out_pdf_summary, p_forest, width = 7, height = height, device = cairo_pdf)
        cat(sprintf("  Saved combined forest plot (%d species) — %s\n",
                    nrow(res_sig_ord), basename(out_pdf_summary)))
    } else {
        message("  No significant species — skipping combined forest plot")
    }

    invisible(res_meta)
}

# ══════════════════════════════════════════════════════════════════════════════
# PRIMARY — unadjusted main models
# ══════════════════════════════════════════════════════════════════════════════

res_primary <- run_meta_analysis(
    beam_file       = "results/2_trials/beam/linda/linda_results_V4_vs_V2.csv",
    salt3_file      = "results/2_trials/salt3/linda/linda_results_all.csv",
    out_csv         = "results/2_trials/combined/combined/linda_metaanalysis.csv",
    out_pdf_detail  = "results/2_trials/combined/combined/linda_metaanalysis_forestplots.pdf",
    out_pdf_summary = "results/2_trials/combined/combined/linda_metaanalysis_forestplot_summary.pdf",
    label           = "PRIMARY"
)

# ══════════════════════════════════════════════════════════════════════════════
# DOSE-RESPONSE — log2FC per 100 mmol/24h within-person change in urine sodium
# ══════════════════════════════════════════════════════════════════════════════

run_meta_analysis(
    beam_file       = "results/2_trials/beam/linda/linda_results_doseresponse_urinesodium.csv",
    salt3_file      = "results/2_trials/salt3/linda/linda_results_doseresponse_urinesodium.csv",
    out_csv         = "results/2_trials/combined/combined/linda_metaanalysis_doseresponse.csv",
    out_pdf_detail  = "results/2_trials/combined/combined/linda_metaanalysis_doseresponse_forestplots.pdf",
    out_pdf_summary = "results/2_trials/combined/combined/linda_metaanalysis_doseresponse_forestplot_summary.pdf",
    label           = "DOSE-RESPONSE",
    effect_label    = "per 100 mmol/24h urine Na"
)

# ══════════════════════════════════════════════════════════════════════════════
# BOXPLOTS — PRIMARY meta-analysis-significant species, low vs high salt
# ══════════════════════════════════════════════════════════════════════════════
# Species with pooled p < 0.05 in the PRIMARY (unadjusted) meta-analysis above.
# Uses the merged MetaPhlAn table (both studies) with the same low/high salt
# harmonisation as scripts/2_trials/2_composition/1_combined_saltanalysis.R: BEAM V2 =
# low, V4 = high, V5 washout dropped (BEAM has no low/high-salt equivalent
# for V5, so it never enters this plot).

cond_colors <- c("low" = "#1F77B4FF", "high" = "#FF7F0EFF")

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

mp_raw_merged <- read_tsv("data/processed_data/metaphlan_merged.txt", show_col_types = FALSE)

mp_species_merged <- mp_raw_merged %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0)

meta_merged <- tibble(sample_id = mp_species_merged$sample_id) %>%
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
        !is.na(salt_condition)   # drops BEAM V5 washout and any unmatched
    ) %>%
    mutate(
        salt_condition = factor(salt_condition, levels = c("low", "high")),
        study          = factor(study, levels = c("SALT3", "BEAM"))
    )

# CLR-transform (visualisation only), over the full composition incl. GGB bins
all_species_cols_merged <- setdiff(names(mp_species_merged), "sample_id")
species_mat_merged <- as.matrix(mp_species_merged[, all_species_cols_merged])

# Per-species pseudocount: half that species' own smallest observed non-zero
# value, rather than one constant shared across species of very different
# typical abundance.
clr_pseudo <- apply(species_mat_merged, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
clr_pseudo[is.na(clr_pseudo)] <- min(clr_pseudo, na.rm = TRUE)

clr_log_mat_merged <- log2(sweep(species_mat_merged, 2, clr_pseudo, "+"))
clr_mat_merged <- clr_log_mat_merged - rowMeans(clr_log_mat_merged)
colnames(clr_mat_merged) <- all_species_cols_merged
mp_species_clr_merged <- bind_cols(mp_species_merged["sample_id"], as_tibble(clr_mat_merged))

df_clr_merged <- meta_merged %>% left_join(mp_species_clr_merged, by = "sample_id")

make_plot_meta_species <- function(sp, taxname, df, pval, qval) {
    df$y    <- df[[sp]]
    df_plot <- df %>% filter(!is.na(y))

    line_df <- df_plot %>%
        group_by(participant_id) %>%
        filter(n() == 2) %>%
        ungroup()

    ggplot(df_plot, aes(x = salt_condition, y = y)) +
        geom_line(data = line_df, aes(group = participant_id),
                  colour = "grey60", alpha = 0.5, linewidth = 0.4) +
        geom_boxplot(aes(fill = salt_condition), alpha = 0.45,
                     outlier.shape = NA, width = 0.55) +
        geom_point(aes(shape = study), colour = "grey30", size = 1.2, alpha = 0.8,
                   position = position_jitter(width = 0.08, seed = 1)) +
        scale_fill_manual(values = cond_colors, guide = "none") +
        scale_shape_manual(values = c("SALT3" = 16, "BEAM" = 17), name = "Study") +
        scale_x_discrete(labels = c("low" = "Low salt", "high" = "High salt")) +
        labs(title = taxname,
             subtitle = sprintf("Meta-analysis: p = %s", fmt_p(pval)),
             x = "", y = "CLR abundance") +
        theme_Publication()
}

save_meta_plots <- function(res_sub, df_sub, filename) {
    if (nrow(res_sub) == 0) {
        message("  No species — skipping ", basename(filename))
        return(invisible(NULL))
    }
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_meta_species(res_sub$species[i], res_sub$Tax[i],
                               df_sub, res_sub$pval[i], res_sub$qval[i]))
    n  <- length(plist)
    nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc,
                    common.legend = TRUE, legend = "bottom")
    ggsave(pl, filename = filename,
           width = nc * 4, height = nr * 4, limitsize = FALSE, device = cairo_pdf)
    message(sprintf("  Saved %d plots — %s", n, basename(filename)))
}

sig_primary <- res_primary %>% filter(pval < 0.05) %>% arrange(pval)
sig_up      <- sig_primary %>% filter(pooled_log2FC > 0)
sig_down    <- sig_primary %>% filter(pooled_log2FC < 0)
cat(sprintf("\nPRIMARY meta-analysis species (p<0.05) for boxplots: %d (up: %d, down: %d)\n",
            nrow(sig_primary), nrow(sig_up), nrow(sig_down)))
save_meta_plots(sig_up,   df_clr_merged, "results/2_trials/combined/combined/linda_metaanalysis_boxplots_increased.pdf")
save_meta_plots(sig_down, df_clr_merged, "results/2_trials/combined/combined/linda_metaanalysis_boxplots_decreased.pdf")

message("\nDone. All outputs written to results/2_trials/combined/combined/")
