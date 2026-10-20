# Combined SALT-3 + BEAM salt-gene analysis — per sample
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Harmonised salt condition across studies (same as 1_combined_saltanalysis.R):
#   "low"  = SALT-3 LSD  | BEAM V2 (baseline)
#   "high" = SALT-3 HSD  | BEAM V4 (4 weeks intervention)
#
# Per osmoadaptation gene, log10-transformed gene abundance
# (profile_gene_counts.tsv: gene x sample, RPKM-like). Genes with near-zero
# detection pooled across both studies are dropped before testing (same
# gene set used in all three analyses below, for comparability). FDR applied
# once per analysis, across all tested genes.
#
# Run in three stages, same convention as 1a_linda_metaanalysis.R:
#   1. SALT-3 only  — y ~ salt_condition + (1|participant_id)  -> results/2_trials/combined/saltgenes
#   2. BEAM only    — y ~ salt_condition + (1|participant_id)  -> results/2_trials/combined/saltgenes_beam
#   3. Pooled       — y ~ salt_condition + study + (1|participant_id) -> results/2_trials/combined/combined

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

cond_colors <- c("low" = "#1F77B4FF", "high" = "#FF7F0EFF")

dir.create("results/2_trials/combined/saltgenes",      recursive = TRUE, showWarnings = FALSE)
dir.create("results/2_trials/combined/saltgenes_beam", recursive = TRUE, showWarnings = FALSE)
dir.create("results/2_trials/combined/combined",       recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════

# ── BEAM placebo participant IDs ───────────────────────────────────────────────
beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

# ── Salt gene profiles — samples x genes ───────────────────────────────────────
read_gene_profile <- function(path) {
    read_tsv(path, show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "sample_id", values_to = "value") %>%
        pivot_wider(names_from = gene, values_from = value)
}

genes_salt <- read_gene_profile("data/SALT/profile_gene_counts.tsv")
genes_beam <- read_gene_profile("data/BEAM/profile_gene_counts.tsv")

df_genes <- bind_rows(genes_salt, genes_beam)
min_precision <- 0.7
genes_low_prec <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond", family %in% names(df_genes), precision < min_precision) %>%
    pull(family)
df_genes      <- df_genes %>% select(-all_of(genes_low_prec))
gene_cols_all <- setdiff(names(df_genes), "sample_id")
cat(sprintf("Dropped %d gene(s) with DIAMOND precision < %.1f: %s\n", length(genes_low_prec),
            min_precision, paste(sort(genes_low_prec), collapse = ", ")))
cat(sprintf("Gene panel after precision filter: %d\n", length(gene_cols_all)))

mat_full <- df_genes %>% column_to_rownames("sample_id")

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

# ── Gene prevalence filter — pooled across both studies ───────────────────────
# Drops genes that are essentially never detected pooled across studies
# (e.g. ectA, ectC), which would otherwise fail to converge or carry no signal.
# Applied once, pooled, so SALT-3-only, BEAM-only and pooled analyses all test
# the same gene set and stay directly comparable.
detect_thr <- 0.10
gene_prev <- vapply(gene_cols_all, function(g)
    sum(mat[[g]] > 0, na.rm = TRUE) / nrow(mat), numeric(1))
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("\nGenes passing detection filter (>=%.0f%% of pooled samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))
cat("Dropped: ", paste(setdiff(gene_cols_all, gene_keep), collapse = ", "), "\n")

# ── log10-transform ─────────────────────────────────────────────────────────
# Per-gene pseudocount: half that gene's own smallest observed non-zero
# RPKM, rather than one constant shared across genes of very different
# typical abundance.
gene_mat <- as.matrix(mat[meta$sample_id, gene_keep])
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)

log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
mat_log <- as_tibble(log_mat, rownames = "sample_id")

df_log <- meta %>% left_join(mat_log, by = "sample_id")

# ══════════════════════════════════════════════════════════════════════════════
# LMM + PLOT HELPERS — shared by the per-study and pooled analyses below
# ══════════════════════════════════════════════════════════════════════════════

# include_study = FALSE drops the study covariate (used for the per-study
# analyses, where it would be inestimable — only one study is present).
fit_gene_lmm <- function(df, gene, include_study) {
    p_col <- "Pr(>|t|)"
    df$y  <- df[[gene]]
    form <- if (include_study) {
        y ~ salt_condition + study + (1 | participant_id)
    } else {
        y ~ salt_condition + (1 | participant_id)
    }
    fit <- tryCatch(
        suppressWarnings(lmer(form, data = df, REML = FALSE)),
        error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)
    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) return(NULL)
    r <- grep("^salt_conditionhigh$", rownames(coef_tab))
    if (length(r) == 0) return(NULL)
    tibble(
        gene     = gene,
        estimate = round(coef_tab[r, "Estimate"], 4),
        se       = round(coef_tab[r, "Std. Error"], 4),
        ci_low   = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
        ci_high  = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
        pval     = round(coef_tab[r, p_col], 5)
    )
}

make_plot_combined <- function(gene, df, pval, qval, label) {
    df$y    <- df[[gene]]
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
            title    = gene,
            subtitle = sprintf("%s: p = %s", label, fmt_p(pval)),
            x        = "",
            y        = "log10 gene abundance"
        ) +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)],
                    nrow = nr, ncol = nc,
                    common.legend = TRUE, legend = "bottom")
    ggsave(pl, filename = filename,
           width = nc * 4, height = nr * 4, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

plot_group <- function(res_sub, df_sub, filename, label) {
    if (nrow(res_sub) == 0) {
        message("  No genes — skipping ", basename(filename))
        return(invisible(NULL))
    }
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_combined(res_sub$gene[i], df_sub, res_sub$pval[i], res_sub$qval[i], label))
    arrange_and_save(plist, filename)
    message(sprintf("  Saved %d plots — %s", nrow(res_sub), basename(filename)))
}

# Runs the LMM per gene, FDR-corrects, writes the results CSV, and saves
# increased/decreased plot panels — used for SALT-3 alone, BEAM alone, and
# the pooled model below.
run_gene_lmm_analysis <- function(df, out_dir, label, include_study) {
    cat(sprintf("\n[%s] Running LMMs (%d participants)...\n", label, n_distinct(df$participant_id)))
    res <- bind_rows(lapply(gene_keep, function(g) fit_gene_lmm(df, g, include_study)))
    if (nrow(res) > 0) {
        res <- res %>%
            mutate(qval = p.adjust(pval, method = "fdr"),
                   sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                                    pval < 0.05 ~ "*", TRUE ~ "")) %>%
            arrange(pval)
    }
    cat(sprintf("[%s] Modelled genes: %d / %d (rest failed to converge)\n",
                label, nrow(res), length(gene_keep)))
    cat(sprintf("[%s] Significant (p < 0.05): %d | (q < 0.05): %d\n",
                label, sum(res$pval < 0.05, na.rm = TRUE), sum(res$qval < 0.05, na.rm = TRUE)))

    write.csv2(res, file.path(out_dir, "saltgenes_lmm_results.csv"), row.names = FALSE)

    hi_up   <- res %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
    hi_down <- res %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
    cat(sprintf("[%s] High vs low — increased: %d, decreased: %d\n", label, nrow(hi_up), nrow(hi_down)))
    plot_group(hi_up,   df, file.path(out_dir, "saltgenes_lmm_plots_increased.pdf"), label)
    plot_group(hi_down, df, file.path(out_dir, "saltgenes_lmm_plots_decreased.pdf"), label)

    invisible(res)
}

# ══════════════════════════════════════════════════════════════════════════════
# STAGE 1-2: PER-STUDY LMMs — SALT-3 alone, then BEAM alone
# ══════════════════════════════════════════════════════════════════════════════

res_salt3 <- run_gene_lmm_analysis(
    df_log %>% filter(study == "SALT3"),
    "results/2_trials/combined/saltgenes", "SALT-3", include_study = FALSE
)

res_beam <- run_gene_lmm_analysis(
    df_log %>% filter(study == "BEAM"),
    "results/2_trials/combined/saltgenes_beam", "BEAM", include_study = FALSE
)

# ══════════════════════════════════════════════════════════════════════════════
# STAGE 3: POOLED LMM PER GENE
# ══════════════════════════════════════════════════════════════════════════════

res_all <- run_gene_lmm_analysis(
    df_log, "results/2_trials/combined/combined", "Pooled", include_study = TRUE
)

message("\nDone. Per-study outputs written to results/2_trials/combined/saltgenes(_beam)/, pooled outputs to results/2_trials/combined/combined/")
