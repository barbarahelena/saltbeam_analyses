# Osmoadaptation gene abundance: baseline vs follow-up — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: within participants who were sequenced at both visits (~9 years
# apart), how stable is each osmoadaptation gene's abundance over time? A
# gene whose baseline and follow-up abundance correlate strongly reflects a
# consistent, host/strain-level trait; a gene with no correlation suggests
# the signal in 1_saltgenes_outcomes_helius.R is closer to visit-level noise.
#
# Design: one row per participant with both visits sequenced —
#   x = baseline log10 gene abundance, y = follow-up log10 gene abundance
#   test = Spearman correlation (rank-based: robust to the zero-inflated,
#          right-skewed shape of RPKM-like abundance; invariant to the log10
#          transform, which is applied only so the scatter plots are legible)
#
# Gene panel: same detection filter and matched-sample setup as
# 1_saltgenes_outcomes_helius.R, independently re-derived here so this script
# runs standalone. FDR applied once, across all genes tested.

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)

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

dir.create("results/1_helius/saltgenes_helius", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD, MATCH & FILTER (same as 1_saltgenes_outcomes_helius.R)
# ══════════════════════════════════════════════════════════════════════════════

clin <- readRDS("data/HELIUS/clinicaldata_long.RDS")

genes_wide <- read_tsv("data/HELIUS/profile_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "sampleID", values_to = "value") %>%
    pivot_wider(names_from = gene, values_from = value)

min_precision <- 0.7
genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
genes_low_prec  <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond", family %in% genes_in_matrix, precision < min_precision) %>%
    pull(family)
genes_wide    <- genes_wide %>% select(-all_of(genes_low_prec))
gene_cols_all <- setdiff(names(genes_wide), "sampleID")
cat(sprintf("Dropped %d gene(s) with DIAMOND precision < %.1f: %s\n", length(genes_low_prec),
            min_precision, paste(sort(genes_low_prec), collapse = ", ")))
cat(sprintf("Gene panel after precision filter: %d\n", length(gene_cols_all)))

df <- clin %>%
    inner_join(genes_wide, by = "sampleID") %>%
    mutate(timepoint = factor(timepoint, levels = c("baseline", "follow-up")))

cat(sprintf("Matched samples: %d  |  Participants: %d  |  baseline: %d  |  follow-up: %d\n",
            nrow(df), n_distinct(df$ID),
            sum(df$timepoint == "baseline"), sum(df$timepoint == "follow-up")))

# ── Drop near-empty gene profiles (same threshold as the outcomes script) ─────
min_genes_detected <- 10
gene_mat_raw <- as.matrix(df[gene_cols_all])
gene_mat_raw[is.na(gene_mat_raw)] <- 0
sample_richness_all <- rowSums(gene_mat_raw > 0)
n_dropped <- sum(sample_richness_all < min_genes_detected)
if (n_dropped > 0) {
    cat(sprintf("Dropping %d sample(s) with <%d/%d genes detected: %s\n",
                n_dropped, min_genes_detected, length(gene_cols_all),
                paste(df$sampleID[sample_richness_all < min_genes_detected], collapse = ", ")))
    df <- df[sample_richness_all >= min_genes_detected, ]
}

# ── Keep only participants sequenced at both visits ────────────────────────────
paired_ids <- df %>%
    group_by(ID) %>%
    filter(n() == 2, all(c("baseline", "follow-up") %in% as.character(timepoint))) %>%
    pull(ID) %>%
    unique()

df <- df %>% filter(ID %in% paired_ids)

cat(sprintf("Paired participants (both visits sequenced): %d\n", n_distinct(df$ID)))

# ── Gene prevalence filter — pooled across the paired sample set ──────────────
detect_thr <- 0.10
gene_mat_all <- as.matrix(df[gene_cols_all])
gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))
cat("Dropped: ", paste(setdiff(gene_cols_all, gene_keep), collapse = ", "), "\n")

# ── log10-transform — per-gene pseudocount, same convention as the outcomes script ──
gene_mat <- as.matrix(df[gene_keep])
gene_mat[is.na(gene_mat)] <- 0
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)

df <- bind_cols(df, as_tibble(log_mat))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — BASELINE VS FOLLOW-UP CORRELATION, PER GENE
# ══════════════════════════════════════════════════════════════════════════════

fit_gene_corr <- function(df, gene) {
    col <- paste0("log_", gene)
    wide <- df %>%
        select(ID, timepoint, value = all_of(col)) %>%
        pivot_wider(names_from = timepoint, values_from = value) %>%
        filter(!is.na(baseline), !is.na(`follow-up`))

    if (nrow(wide) < 20) return(NULL)

    ct <- suppressWarnings(cor.test(wide$baseline, wide$`follow-up`, method = "spearman"))

    tibble(
        gene = gene,
        n    = nrow(wide),
        rho  = round(unname(ct$estimate), 4),
        pval = round(ct$p.value, 5)
    )
}

cat(sprintf("\nRunning Spearman correlations for %d genes...\n", length(gene_keep)))

res <- bind_rows(lapply(gene_keep, fit_gene_corr, df = df)) %>%
    mutate(qval = p.adjust(pval, method = "fdr"),
           sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                             pval < 0.05 ~ "*", TRUE ~ "")) %>%
    arrange(desc(rho))

cat(sprintf("Modelled genes: %d / %d\n", nrow(res), length(gene_keep)))
cat(sprintf("Significant (p < 0.05): %d | (q < 0.05): %d\n",
            sum(res$pval < 0.05, na.rm = TRUE), sum(res$qval < 0.05, na.rm = TRUE)))

write.csv2(res, "results/1_helius/saltgenes_helius/baseline_followup_correlations.csv",
           row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# One baseline-vs-follow-up scatter per gene, ordered by descending rho.
# Dashed line = identity (no change); solid line = linear fit.

make_scatter <- function(df, gene, rho, pval, n) {
    col  <- paste0("log_", gene)
    wide <- df %>%
        select(ID, timepoint, value = all_of(col)) %>%
        pivot_wider(names_from = timepoint, values_from = value) %>%
        filter(!is.na(baseline), !is.na(`follow-up`))

    lims <- range(c(wide$baseline, wide$`follow-up`))

    ggplot(wide, aes(x = baseline, y = `follow-up`)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "#1F77B4FF", size = 1.2, alpha = 0.6) +
        coord_equal(xlim = lims, ylim = lims) +
        labs(title = gene,
             subtitle = sprintf("n = %d | rho = %.2f | p = %s", n, rho, fmt_p(pval)),
             x = "Baseline (log10 gene abundance)",
             y = "Follow-up (log10 gene abundance)") +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 4, height = nr * 4, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

if (nrow(res) > 0) {
    plist <- lapply(seq_len(nrow(res)), function(i)
        make_scatter(df, res$gene[i], res$rho[i], res$pval[i], res$n[i]))
    arrange_and_save(plist, "results/1_helius/saltgenes_helius/plots_baseline_followup_correlation.pdf")
    cat(sprintf("Plotted %d genes\n", nrow(res)))
}

message("\nDone. Results written to results/1_helius/saltgenes_helius/")
