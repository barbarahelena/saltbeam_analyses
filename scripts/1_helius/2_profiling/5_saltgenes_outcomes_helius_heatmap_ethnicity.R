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

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")

# Outcome panels, their labels and the per-panel FDR.
source("scripts/outcome_panels.R")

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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_ethnicity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

outcome_display <- c(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR",
    HbA1c = "HbA1c", TC = "Total chol.", HDL = "HDL", LDL = "LDL", Trig = "Triglycerides",
    HT_BPMed = "Hypertension", MetSyn = "Metabolic syndrome", DM = "Diabetes"
)
binary_set <- c("HT_BPMed", "MetSyn", "DM")

# Same exclusion as 1c/3a/4 — see those scripts for why.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")

# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
outcome_display <- cohort_keep_outcomes(outcome_display)
binary_set      <- cohort_keep_outcomes(binary_set)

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
    clin <- helius_clinical() %>%
        filter(timepoint == tp_filter, EthnicityTot == eth_filter)

    genes_wide <- read_profile_counts("HELIUS", long = FALSE)

    genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
    gene_cols_all   <- profile_gene_gate(genes_in_matrix)
    genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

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
        mutate(ethnicity = eth_label, timepoint = tp_label) %>%
        arrange(outcome, pval)
    # The FDR family is the outcome panel, so correction waits until every
    # stratum has been fitted — see scripts/outcome_panels.R. The per-stratum
    # CSVs are written from the corrected table.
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
)) %>%
    add_outcome_panel() %>%
    panel_fdr(within = c("ethnicity", "timepoint")) %>%
    arrange(panel, ethnicity, timepoint, pval)

cat("\n=== FDR within each outcome panel, per ethnicity and visit ===\n")
report_panel_fdr(res, within = c("ethnicity", "timepoint"))

for (k in unique(paste(res$ethnicity, res$timepoint, sep = "|"))) {
    parts <- strsplit(k, "|", fixed = TRUE)[[1]]
    write.csv2(res %>% filter(ethnicity == parts[1], timepoint == parts[2]),
               sprintf(file.path(out_dir, "lm_%s_%s.csv"), parts[1], parts[2]),
               row.names = FALSE)
}

write.csv2(res, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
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
        timepoint   = factor(timepoint, levels = c("baseline", "follow-up")),
        ethnicity   = factor(ethnicity, levels = c("Dutch", "SAS")),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

# One figure per outcome panel. Gene order comes from hierarchical clustering
# of the association profile across that panel's outcome x ethnicity x
# timepoint cells (missing cells treated as "no association", 0, for
# clustering only — they stay blank in the heatmap).
build_heatmap <- function(res_panel, panel) {
    if (nrow(res_panel) == 0) {
        cat(sprintf("  %s: no cells, skipped\n", panel))
        return(invisible(NULL))
    }
    prof_mat <- res_panel %>%
        mutate(col = paste(outcome, ethnicity, timepoint, sep = "__")) %>%
        select(gene, col, signed_logp) %>%
        pivot_wider(names_from = col, values_from = signed_logp) %>%
        column_to_rownames("gene") %>%
        as.matrix()
    prof_mat[is.na(prof_mat)] <- 0
    gene_order <- rownames(prof_mat)[hclust(dist(prof_mat), method = "average")$order]

    res_panel <- res_panel %>%
        mutate(gene = factor(gene, levels = gene_order), outcome = fct_drop(outcome))
    lim   <- max(abs(res_panel$signed_logp), na.rm = TRUE)
    n_out <- n_distinct(res_panel$outcome)

    p <- ggplot(res_panel, aes(x = outcome, y = gene, fill = signed_logp)) +
        geom_tile(colour = "white") +
        panel_sig_layers(4.2) +
        scale_fill_gradientn(
            colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
            na.value = "grey95", name = "sign(β) × -log10(p)"
        ) +
        scale_x_discrete(labels = panel_outcome_labels(panel)) +
        facet_grid(ethnicity ~ timepoint) +
        labs(x = "", y = "",
             title = sprintf("Osmoadaptation genes vs %s — HELIUS, by ethnicity",
                             outcome_panel_label(panel)),
             subtitle = sprintf("y ~ x + Age within each ethnicity  |  %s",
                                panel_fdr_legend(panel, nrow(res_panel) / 4))) +
        theme_Publication() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid  = element_blank(),
            legend.key.width = unit(1.2, "cm")
        )

    filename <- sprintf(file.path(out_dir, "heatmap_saltgenes_%s_ethnicity.pdf"),
                        outcome_panel_slug(panel))
    ggsave(filename, p,
           width = max(6, 1.3 * n_out * 2 + 2.8),
           height = 0.4 * length(gene_order) + 3.6,
           limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s\n", filename))
    invisible(p)
}

for (pn in outcome_panel_levels) build_heatmap(res %>% filter(panel == pn), pn)
message(sprintf("\nDone. Results written to %s/", out_dir))
