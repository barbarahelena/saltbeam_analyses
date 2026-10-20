# Two-stage random-effects meta-analysis of the per-study pathway LinDA results
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Pathway-level counterpart of scripts/2_trials/2_composition/1a_linda_metaanalysis.R —
# combines the independently-run LinDA differential abundance results from
# BEAM (placebo, V4 vs V2) and SALT-3 (all participants, HSD vs LSD) via
# metafor::rma() per pathway. Two-stage (rather than one pooled LinDA call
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
#                Produced by scripts/2_trials/1_per_study/beam/7a_linda_pathways_beam.R and
#                scripts/2_trials/1_per_study/salt3/7a_linda_pathways.R respectively.
#
# Only pathways that survive BOTH studies' prevalence/abundance filters
# (matched: 20% prevalence, 0.05% mean abundance in both scripts) have an
# effect estimate from each study and can be meta-analyzed; pathways filtered
# out in one study, or missing the adjustment covariates, are dropped from
# the relevant analysis.

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(metafor)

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

truncate_label <- function(x, n = 45) {
    ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

dir.create("results/2_trials/combined/combined", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# PER-PATHWAY RANDOM-EFFECTS META-ANALYSIS (metafor::rma, REML)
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
        select(pathway_id, description, log2FC, lfcSE, pval) %>%
        rename_with(~ paste0(.x, "_beam"), c(log2FC, lfcSE, pval))

    salt3 <- read_csv2(salt3_file, show_col_types = FALSE) %>%
        select(pathway_id, log2FC, lfcSE, pval) %>%
        rename_with(~ paste0(.x, "_salt3"), c(log2FC, lfcSE, pval))

    df_meta <- inner_join(beam, salt3, by = "pathway_id")
    cat(sprintf("\n[%s] Pathways in BEAM: %d | SALT-3: %d | overlap (meta-analyzed): %d\n",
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
        select(pathway_id, description, log2FC_beam, lfcSE_beam, pval_beam,
               log2FC_salt3, lfcSE_salt3, pval_salt3,
               pooled_log2FC, pooled_se, ci_low, ci_high, pval, qval, sig,
               tau2, I2, QEp)

    write.csv2(res_meta, out_csv, row.names = FALSE)
    cat(sprintf("Saved %s — %d pathways meta-analyzed, %d significant (p<0.05), %d (q<0.05)\n",
                basename(out_csv), nrow(res_meta), sum(res_meta$pval < 0.05), sum(res_meta$qval < 0.05)))
    cat(sprintf("Pathways with I2 > 50%% (moderate/high heterogeneity): %d\n",
                sum(res_meta$I2 > 50, na.rm = TRUE)))

    res_sig <- res_meta %>%
        filter(pval < 0.05) %>%
        mutate(sig_q = qval < 0.05)

    # Detailed forest plots — one page per significant pathway, showing each
    # study's individual estimate plus the pooled REML diamond.
    cat(sprintf("Drawing detailed forest plots for %d significant pathways...\n", nrow(res_sig)))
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
            title(main = sprintf("%s  (p = %.4f)",
                                  truncate_label(r$description, 55), r$pval),
                  cex.main = 0.8)
        }
        dev.off()
        cat(sprintf("  Saved %d forest plots — %s\n", nrow(res_sig), basename(out_pdf_detail)))
    } else {
        message("  No significant pathways — skipping detailed forest plots")
    }

    # Single combined forest plot — pooled REML estimate per pathway (no
    # per-study breakdown), ordered by effect size. Point shape encodes
    # significance after BH correction (closed = q<0.05, open = q>=0.05).
    # Keyed on pathway_id (guaranteed unique) rather than the truncated
    # description, since two different pathways can truncate to the same
    # display label.
    res_sig_ord <- res_sig %>%
        arrange(pooled_log2FC) %>%
        mutate(pathway_id = factor(pathway_id, levels = pathway_id))
    label_lookup <- setNames(truncate_label(res_sig_ord$description), res_sig_ord$pathway_id)

    cat(sprintf("Drawing combined summary forest plot for %d significant pathways...\n", nrow(res_sig_ord)))
    if (nrow(res_sig_ord) > 0) {
        p_forest <- ggplot(res_sig_ord, aes(x = pooled_log2FC, y = pathway_id)) +
            geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
            geom_segment(aes(x = ci_low, xend = ci_high, yend = pathway_id),
                         colour = "grey40", linewidth = 0.5) +
            geom_point(aes(shape = sig_q), size = 2.5, colour = "black") +
            scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                                labels = c(`TRUE` = "q < 0.05", `FALSE` = "q ≥ 0.05"),
                                name = "BH-adjusted\nsignificance") +
            scale_y_discrete(labels = label_lookup) +
            labs(x = sprintf("Pooled log2 fold change (REML, %s)", effect_label), y = "",
                 title = sprintf("%s meta-analysis — pathways with p < 0.05", label)) +
            theme_Publication() +
            theme(axis.text.y = element_text(size = rel(0.75)))

        height <- max(3, 0.3 * nrow(res_sig_ord) + 1.5)
        ggsave(out_pdf_summary, p_forest, width = 8, height = height, device = cairo_pdf)
        cat(sprintf("  Saved combined forest plot (%d pathways) — %s\n",
                    nrow(res_sig_ord), basename(out_pdf_summary)))
    } else {
        message("  No significant pathways — skipping combined forest plot")
    }

    invisible(res_meta)
}

# ══════════════════════════════════════════════════════════════════════════════
# PRIMARY — unadjusted main models
# ══════════════════════════════════════════════════════════════════════════════

run_meta_analysis(
    beam_file       = "results/2_trials/beam/linda_pathways/linda_results_V4_vs_V2.csv",
    salt3_file      = "results/2_trials/salt3/linda_pathways/linda_results_all.csv",
    out_csv         = "results/2_trials/combined/combined/linda_pathways_metaanalysis.csv",
    out_pdf_detail  = "results/2_trials/combined/combined/linda_pathways_metaanalysis_forestplots.pdf",
    out_pdf_summary = "results/2_trials/combined/combined/linda_pathways_metaanalysis_forestplot_summary.pdf",
    label           = "PRIMARY"
)

# ══════════════════════════════════════════════════════════════════════════════
# DOSE-RESPONSE — log2FC per 100 mmol/24h within-person change in urine sodium
# ══════════════════════════════════════════════════════════════════════════════

run_meta_analysis(
    beam_file       = "results/2_trials/beam/linda_pathways/linda_results_doseresponse_urinesodium.csv",
    salt3_file      = "results/2_trials/salt3/linda_pathways/linda_results_doseresponse_urinesodium.csv",
    out_csv         = "results/2_trials/combined/combined/linda_pathways_metaanalysis_doseresponse.csv",
    out_pdf_detail  = "results/2_trials/combined/combined/linda_pathways_metaanalysis_doseresponse_forestplots.pdf",
    out_pdf_summary = "results/2_trials/combined/combined/linda_pathways_metaanalysis_doseresponse_forestplot_summary.pdf",
    label           = "DOSE-RESPONSE",
    effect_label    = "per 100 mmol/24h urine Na"
)

message("\nDone. All outputs written to results/2_trials/combined/combined/")