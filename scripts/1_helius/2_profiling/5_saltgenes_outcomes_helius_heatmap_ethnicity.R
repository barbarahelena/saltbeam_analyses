# Osmoadaptation gene x outcome associations, stratified by ethnicity — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: 1c's Age-adjusted heatmap dropped EthnicityTot as a
# covariate, which reopened substantial confounding for outcomes that
# differ sharply by ethnic group in this cohort (HbA1c, WHR, Diabetes) —
# see 1c's header. This script asks the question the other way round:
# instead of adjusting for ethnicity, stratify by it, so each association
# is estimated *within* a single ethnic group and can't be driven by
# between-group differences at all.
#
# Only two ethnic groups have gene-sequencing data in this cohort: Dutch
# and South-Asian Surinamese (SAS) — ~237 participants each, at both
# visits. All other EthnicityTot groups (African Surinamese, Ghanaian,
# Turkish, Moroccan, Other) have zero participants in profile_gene_counts.tsv
# and are not modelled here.
#
# Design: like 1a/1b, but refit independently within each of the 4 strata
# (Dutch/SAS x baseline/follow-up) — this script fits its own models
# (unlike 1c, which only re-plots 1a/1b's output) since 1a/1b never
# stratified by ethnicity —
#   predictor  = per-gene log10 abundance (RPKM-like), same osmoadaptation
#                gene panel as 1a/1b/1c
#   outcome    = BP / cardiometabolic value at that visit
#   model      = lm(y ~ x + Age + Sex) — no EthnicityTot term: it's constant
#                within each stratum, so it can't be adjusted for or bias
#                the estimate (glm, family = binomial, for binary outcomes)
#
# Gene panel: detection filter (>=10% of samples) applied independently
# within each of the 4 strata (same convention as 1a/1b, extended one level
# further) — a gene passing in one stratum but not another shows up in that
# stratum's cells only, exactly like CVD's blank cell in 1c. The same 4
# genes are excluded as in 1c/3a/4 (opuAC, opuCC, betA, otsA_otsB_fused —
# see 1c for why).
#
# Outcomes: SBP, DBP, MAP, BMI, WHR, HbA1c, TC, HDL, LDL, Trig (continuous);
# HT_BPMed, MetSyn, DM (binary). CVD excluded — too few cases (same as 1a/1b).
# FDR is applied once per outcome per stratum, across genes tested — each
# of the 4 strata is its own independent FDR family, same as 1a/1b treat
# each visit independently. With ~237 participants per stratum (roughly
# half of 1a/1b's pooled ~471), this is noticeably less powered than the
# pooled heatmaps — expect fewer significant cells even for real effects.

library(tidyverse)
library(ggthemes)
library(ggsci)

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

dir.create("results/1_helius/saltgenes_helius_ethnicity", recursive = TRUE, showWarnings = FALSE)

outcome_display <- c(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR",
    HbA1c = "HbA1c", TC = "Total chol.", HDL = "HDL", LDL = "LDL", Trig = "Triglycerides",
    HT_BPMed = "Hypertension", MetSyn = "Metabolic syndrome", DM = "Diabetes"
)
binary_set <- c("HT_BPMed", "MetSyn", "DM")

# Same exclusion as 1c/3a/4 — see those scripts for why.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")

# Antihypertensive medication suppresses measured BP, so people on it are
# excluded from the continuous BP outcomes specifically — not from HT_BPMed,
# whose "Yes" case is meant to include people who are being treated for it.
bp_outcomes <- c("SBP", "DBP", "MAP")

# model: y ~ x + Age ; key term: x
fit_gene_model <- function(df, gene_col, outcome, binary) {
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    df$y  <- df[[outcome]]
    df$x  <- df[[gene_col]]
    df    <- df %>% filter(!is.na(y), !is.na(x), !is.na(Age), !is.na(Sex))
    if (outcome %in% bp_outcomes) df <- df %>% filter(AntiHT == "No")
    if (nrow(df) < 20) return(NULL)

    fit <- tryCatch(
        if (binary) {
            glm(y ~ x + Age + Sex, data = df, family = binomial)
        } else {
            lm(y ~ x + Age + Sex, data = df)
        },
        error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)

    coef_tab <- summary(fit)$coefficients
    if (!p_col %in% colnames(coef_tab)) return(NULL)
    r <- grep("^x$", rownames(coef_tab))
    if (length(r) == 0) return(NULL)

    est <- coef_tab[r, "Estimate"]
    se  <- coef_tab[r, "Std. Error"]

    tibble(
        outcome  = outcome,
        n        = nrow(df),
        estimate = round(est, 4),
        se       = round(se, 4),
        ci_low   = round(est - 1.96 * se, 4),
        ci_high  = round(est + 1.96 * se, 4),
        or       = if (binary) round(exp(est), 4) else NA_real_,
        or_low   = if (binary) round(exp(est - 1.96 * se), 4) else NA_real_,
        or_high  = if (binary) round(exp(est + 1.96 * se), 4) else NA_real_,
        pval     = round(coef_tab[r, p_col], 5)
    )
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD, FILTER & FIT, PER STRATUM (ethnicity x timepoint)
# ══════════════════════════════════════════════════════════════════════════════

process_stratum <- function(eth_filter, eth_label, tp_filter, tp_label) {
    clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
        filter(timepoint == tp_filter, EthnicityTot == eth_filter)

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
        mutate(MAP = (SBP + 2 * DBP) / 3)

    # Drop near-empty gene profiles (same threshold as 1a/1b)
    min_genes_detected <- 10
    gene_mat_raw <- as.matrix(df[gene_cols_all])
    gene_mat_raw[is.na(gene_mat_raw)] <- 0
    sample_richness_all <- rowSums(gene_mat_raw > 0)
    df <- df[sample_richness_all >= min_genes_detected, ]

    # Gene prevalence filter — within this stratum's sample set
    detect_thr <- 0.10
    gene_mat_all <- as.matrix(df[gene_cols_all])
    gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
    gene_keep <- setdiff(names(gene_prev)[gene_prev >= detect_thr], exclude_genes)

    # log10-transform — per-gene pseudocount, same convention as 1a/1b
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

    cat(sprintf("[%s / %s] %d participants | %d/%d genes pass detection\n",
                eth_label, tp_label, nrow(df), length(gene_keep), length(gene_cols_all)))

    res <- bind_rows(lapply(names(outcome_display), function(o)
        bind_rows(lapply(gene_keep, function(g)
            fit_gene_model(df, paste0("log_", g), o, o %in% binary_set) %>%
                {if (!is.null(.)) mutate(., gene = g) else NULL}
        ))
    ))
    if (nrow(res) == 0) {
        cat(sprintf("[%s / %s] No models fitted — skipping\n", eth_label, tp_label))
        return(NULL)
    }

    res <- res %>%
        group_by(outcome) %>%
        mutate(qval = p.adjust(pval, method = "fdr"),
               sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                                 pval < 0.05 ~ "*", TRUE ~ "")) %>%
        ungroup() %>%
        mutate(ethnicity = eth_label, timepoint = tp_label) %>%
        arrange(outcome, pval)

    write.csv2(res, sprintf("results/1_helius/saltgenes_helius_ethnicity/lm_%s_%s.csv", eth_label, tp_label),
               row.names = FALSE)
    res
}

strata <- tribble(
    ~eth_filter,               ~eth_label, ~tp_filter,  ~tp_label,
    "Dutch",                   "Dutch",    "baseline",  "baseline",
    "Dutch",                   "Dutch",    "follow-up", "follow-up",
    "South-Asian Surinamese",  "SAS",      "baseline",  "baseline",
    "South-Asian Surinamese",  "SAS",      "follow-up", "follow-up"
)

res <- bind_rows(pmap(strata, function(eth_filter, eth_label, tp_filter, tp_label)
    process_stratum(eth_filter, eth_label, tp_filter, tp_label)
))

write.csv2(res, "results/1_helius/saltgenes_helius_ethnicity/lm_all_results.csv", row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HEATMAP
# ══════════════════════════════════════════════════════════════════════════════

# Cap at 8 (p ~ 1e-8): pval is stored rounded to 5 decimals, so a very
# strong association can round to exactly 0, giving -log10(p) = Inf — which
# would otherwise send the colour-scale limit to Inf and collapse every
# finite cell to white (same guard as 1c/3a/4).
signed_logp_cap <- 8

res <- res %>%
    mutate(
        outcome     = factor(outcome, levels = names(outcome_display)),
        timepoint   = factor(timepoint, levels = c("baseline", "follow-up")),
        ethnicity   = factor(ethnicity, levels = c("Dutch", "SAS")),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

# Gene order by hierarchical clustering of the association profile across
# all outcome x ethnicity x timepoint cells (missing cells treated as "no
# association", 0, for clustering only — they stay blank in the heatmap).
prof_mat <- res %>%
    mutate(col = paste(outcome, ethnicity, timepoint, sep = "__")) %>%
    select(gene, col, signed_logp) %>%
    pivot_wider(names_from = col, values_from = signed_logp) %>%
    column_to_rownames("gene") %>%
    as.matrix()
prof_mat[is.na(prof_mat)] <- 0
gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

res <- res %>% mutate(gene = factor(gene, levels = gene_order))

lim <- max(abs(res$signed_logp), na.rm = TRUE)

p <- ggplot(res, aes(x = outcome, y = gene, fill = signed_logp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sig), size = 2.6, vjust = 0.75, na.rm = TRUE) +
    scale_fill_gradientn(
        colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
        na.value = "grey95", name = "sign(β) × -log10(p)"
    ) +
    scale_x_discrete(labels = outcome_display) +
    facet_grid(ethnicity ~ timepoint) +
    labs(x = "", y = "",
         title = "Osmoadaptation gene x outcome associations — HELIUS, by ethnicity",
         subtitle = "y ~ x + Age, within each ethnicity  |  * p<0.05   ** p<0.01   *** p<0.001") +
    theme_Publication() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid  = element_blank(),
        legend.key.width = unit(1.2, "cm")
    )

ggsave("results/1_helius/saltgenes_helius_ethnicity/heatmap_saltgenes_outcomes_ethnicity.pdf", p,
       width = 11, height = 0.4 * length(gene_order) + 3, limitsize = FALSE, device = cairo_pdf)

cat("Saved: results/1_helius/saltgenes_helius_ethnicity/heatmap_saltgenes_outcomes_ethnicity.pdf\n")
message("\nDone. Results written to results/1_helius/saltgenes_helius_ethnicity/")
