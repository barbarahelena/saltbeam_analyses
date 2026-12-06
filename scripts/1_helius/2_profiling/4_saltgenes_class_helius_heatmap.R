# Osmoadaptation gene classes vs BP / cardiometabolic outcomes — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: instead of testing 34 individual genes (1a/1b/1c) or the whole
# panel pooled into one "gene load" (2a/2b), does a functional CLASS of
# osmoadaptation genes — glycine betaine transport, trehalose, Na+/H+
# antiport, etc. — associate with BP / cardiometabolic outcomes as a group?
# A class-level view sits between the two: fewer tests than per-gene (so
# nominal p<0.05 carries more weight), but still separates mechanistically
# distinct gene groups that 2a/2b's single pooled load collapses together.
#
# Design: baseline and follow-up handled separately (same cross-sectional
# design as 1a/1b), one row per participant per visit —
#   predictor = per-class log10 abundance (RPKM-like) =
#               log10(summed RPKM across the class's genes that passed that
#               visit's own >=10% detection filter, + pseudocount) — the
#               class-level analogue of 2a/2b's gene_load, computed per
#               class instead of pooled across the whole panel
#   outcome   = BP / cardiometabolic value at that visit
#   model     = lm(y ~ x + Age + Sex), adjusted
#               (glm, family = binomial, for the binary outcomes)
#
# Gene -> class map: reused from gene_class_map in
# scripts/2_trials/4_annotation/4b_saltgenes_metaanalysis_depth.R (defined for the
# SALT-3/BEAM assembly gene panel), with two rows added for genes named
# differently in HELIUS's short-read gene-count profile: otsA_otsB_fused (a
# fused ORF call not present in the assembly panel — mapped to Trehalose)
# and galE (excluded there as core housekeeping, but grouped here with mazG
# under "General stress").
#
# WHAT THE OMNIPRESENCE FILTER DOES TO THESE CLASSES. The map is unchanged, but
# profile_gene_gate() now drops the families most bins carry
# (scripts/omnipresent_genes.R), so classes_present comes out smaller: General
# stress (cspA, mazG, galE) and Mechanosensitive channels (mscL, mscS) lose
# every member and no longer appear as rows. Potassium transport reduces to
# kdpA alone, whose phenotype correlation is NEGATIVE (-0.30 in
# data/refdb_v9_family_ranking.tsv) where the other potassium families are
# positive, so that row now reads as high kdpA load, which tracks LOWER
# reference salt tolerance. Do not read it as the class-level potassium signal
# the full panel gave.
#
# Outcomes: SBP, DBP, MAP, BMI, WHR, HbA1c, TC, HDL, LDL, Trig (continuous);
# HT_BPMed, MetSyn, DM (binary). CVD excluded — too few cases (same as 1a/1b).
# FDR is applied once per outcome PANEL per timepoint, across every class and
# every outcome in that panel. See scripts/outcome_panels.R.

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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_class_helius")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Gene -> functional class map ────────────────────────────────────────────────
gene_class_map <- tribble(
    ~gene,              ~class,
    "betA",             "Glycine betaine synthesis",
    "betB",             "Glycine betaine synthesis",
    "opuBA",            "Glycine betaine synthesis",
    "opuBB",            "Glycine betaine synthesis",
    "opuBC",            "Glycine betaine synthesis",
    "opuAA",            "Glycine betaine transport",
    "opuAB",            "Glycine betaine transport",
    "opuAC",            "Glycine betaine transport",
    "opuCA",            "Glycine betaine transport",
    "opuCB",            "Glycine betaine transport",
    "opuCC",            "Glycine betaine transport",
    "betL",             "Glycine betaine transport",
    "proX",             "Glycine betaine transport",
    "otsA",             "Trehalose",
    "otsB",             "Trehalose",
    "otsA_otsB_fused",  "Trehalose",
    "gshA",             "Glutathione",
    "gshB",             "Glutathione",
    "gshF",             "Glutathione",
    "gor",              "Glutathione",
    "ectA",             "Ectoine",
    "ectB",             "Ectoine",
    "ectC",             "Ectoine",
    "proP",             "Compatible-solute transport",
    "trkA",             "Potassium transport",
    "trkH",             "Potassium transport",
    "ktrA",             "Potassium transport",
    "ktrB",             "Potassium transport",
    "ktrD",             "Potassium transport",
    "kdpA",             "Potassium transport",
    "mrpA",             "Na+/H+ antiport",
    "mrpA_mrpB_fused",  "Na+/H+ antiport",
    "mrpB",             "Na+/H+ antiport",
    "mrpC",             "Na+/H+ antiport",
    "mrpD",             "Na+/H+ antiport",
    "mrpE",             "Na+/H+ antiport",
    "mrpF",             "Na+/H+ antiport",
    "mrpG",             "Na+/H+ antiport",
    "nhaA",             "Na+/H+ antiport",
    "mscL",             "Mechanosensitive channels",
    "mscS",             "Mechanosensitive channels",
    "cspA",             "General stress",
    "mazG",             "General stress",
    "galE",             "General stress"
)

class_order <- c(
    "Glycine betaine synthesis", "Glycine betaine transport", "Trehalose", "Glutathione",
    "Ectoine", "Compatible-solute transport", "Potassium transport", "Na+/H+ antiport",
    "Mechanosensitive channels", "General stress"
)

outcome_display <- c(
    SBP = "SBP", DBP = "DBP", MAP = "MAP", BMI = "BMI", WHR = "WHR",
    HbA1c = "HbA1c", TC = "Total chol.", HDL = "HDL", LDL = "LDL", Trig = "Triglycerides",
    HT_BPMed = "Hypertension", MetSyn = "Metabolic syndrome", DM = "Diabetes"
)
binary_set <- c("HT_BPMed", "MetSyn", "DM")

# Excluded from the class load, same as the per-gene heatmaps (1c, 3a):
# opuAC, opuCC, betA are each carried by essentially one bacterial phylum in
# this cohort, so folding them into a class sum would let one phylum's
# presence/abundance masquerade as a class-level signal; otsA_otsB_fused is
# a fused ORF call that overlaps otsB (both pass the detection filter
# separately), which raises more annotation questions than it answers. No
# class loses all its genes from this exclusion (checked against
# gene_class_map above).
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
fit_class_model <- function(df, class_col, outcome, binary) {
    p_col <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
    df$y  <- df[[outcome]]
    df$x  <- df[[class_col]]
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
# SECTION 1 — LOAD, FILTER & COMPUTE CLASS LOAD, PER VISIT
# ══════════════════════════════════════════════════════════════════════════════

process_timepoint <- function(tp_filter, tp_label) {
    clin <- helius_clinical() %>% filter(timepoint == tp_filter)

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

    # Gene prevalence filter — within this visit's sample set
    detect_thr <- 0.10
    gene_mat_all <- as.matrix(df[gene_cols_all])
    gene_prev <- colSums(gene_mat_all > 0, na.rm = TRUE) / nrow(gene_mat_all)
    gene_keep <- setdiff(names(gene_prev)[gene_prev >= detect_thr], exclude_genes)

    unmapped <- setdiff(gene_keep, gene_class_map$gene)
    if (length(unmapped) > 0) {
        cat(sprintf("[%s] WARNING — genes with no class mapping (excluded from class analysis): %s\n",
                    tp_label, paste(unmapped, collapse = ", ")))
    }
    class_lookup <- gene_class_map %>% filter(gene %in% gene_keep)
    classes_present <- class_order[class_order %in% class_lookup$class]

    # Per-class load: log10(sum RPKM across the class's detected genes + pseudocount)
    gene_mat <- as.matrix(df[gene_keep])
    gene_mat[is.na(gene_mat)] <- 0

    class_mat <- sapply(classes_present, function(cl) {
        genes_in_class <- class_lookup$gene[class_lookup$class == cl]
        raw <- if (length(genes_in_class) == 1) gene_mat[, genes_in_class] else rowSums(gene_mat[, genes_in_class, drop = FALSE])
        pseudo <- min(raw[raw > 0]) / 2
        log10(raw + pseudo)
    })
    colnames(class_mat) <- paste0("class_", classes_present)
    df <- bind_cols(df, as_tibble(class_mat))

    cat(sprintf("[%s] %d participants | %d/%d genes pass detection | classes represented: %d/%d\n",
                tp_label, nrow(df), length(gene_keep), length(gene_cols_all),
                length(classes_present), length(class_order)))

    res <- bind_rows(lapply(classes_present, function(cl) {
        r <- bind_rows(lapply(names(outcome_display), function(o)
            fit_class_model(df, paste0("class_", cl), o, o %in% binary_set)
        ))
        if (nrow(r) == 0) return(NULL)
        r %>% mutate(class = cl)
    }))

    # The FDR family is the outcome panel, so correction waits until both
    # visits have been fitted — see scripts/outcome_panels.R.
    res <- res %>%
        mutate(timepoint = tp_label) %>%
        arrange(outcome, pval)
    res
}

res <- bind_rows(
    process_timepoint("baseline", "baseline"),
    process_timepoint("follow-up", "follow-up")
) %>%
    add_outcome_panel() %>%
    panel_fdr(within = "timepoint") %>%
    arrange(panel, timepoint, pval)

cat("\n=== FDR within each outcome panel, per visit ===\n")
report_panel_fdr(res, within = "timepoint")

write.csv2(res, file.path(out_dir, "lm_all_results.csv"), row.names = FALSE)
cat(sprintf("\nSaved lm_all_results.csv — %d rows total\n", nrow(res)))

for (tp in unique(res$timepoint)) {
    write.csv2(res %>% filter(timepoint == tp),
               sprintf(file.path(out_dir, "lm_%s.csv"), tp),
               row.names = FALSE)
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — HEATMAP
# ══════════════════════════════════════════════════════════════════════════════
# Rows kept in a fixed, biologically grouped order (synthesis/transport pairs
# adjacent) and not clustered — only ~10 classes, so a dendrogram adds
# little and a fixed order is easier to read against the gene_class_map
# comment above.

# Cap at 8 (p ~ 1e-8): pval is stored rounded to 5 decimals, so a very
# strong association can round to exactly 0, giving -log10(p) = Inf — which
# would otherwise send lim to Inf and collapse every finite cell to the
# middle (white) of the colour scale (same guard as 1c/3a).
signed_logp_cap <- 8

res <- res %>%
    mutate(
        timepoint   = factor(timepoint, levels = c("baseline", "follow-up")),
        class       = factor(class, levels = rev(class_order)),
        signed_logp = pmax(pmin(sign(estimate) * -log10(pval), signed_logp_cap), -signed_logp_cap)
    )

build_heatmap <- function(res_panel, panel) {
    if (nrow(res_panel) == 0) {
        cat(sprintf("  %s: no cells, skipped\n", panel))
        return(invisible(NULL))
    }
    res_panel <- res_panel %>% mutate(outcome = fct_drop(outcome))
    lim   <- max(abs(res_panel$signed_logp), na.rm = TRUE)
    n_out <- n_distinct(res_panel$outcome)

    p <- ggplot(res_panel, aes(x = outcome, y = class, fill = signed_logp)) +
        geom_tile(colour = "white") +
        panel_sig_layers(5.4) +
        scale_fill_gradientn(
            colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
            na.value = "grey95", name = "sign(β) × -log10(p)"
        ) +
        scale_x_discrete(labels = panel_outcome_labels(panel)) +
        facet_grid(~ timepoint) +
        labs(x = "", y = "",
             title = sprintf("Osmoadaptation gene classes vs %s — HELIUS (adjusted)",
                             outcome_panel_label(panel)),
             subtitle = panel_fdr_legend(panel, nrow(res_panel) / 2)) +
        theme_Publication() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid  = element_blank(),
            legend.key.width = unit(1.2, "cm")
        )

    filename <- sprintf(file.path(out_dir, "heatmap_saltgenes_class_%s.pdf"),
                        outcome_panel_slug(panel))
    ggsave(filename, p,
           width = max(5.5, 1.3 * n_out * 2 + 2.8),
           height = 0.35 * length(class_order) + 3.4,
           limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s\n", filename))
    invisible(p)
}

for (pn in outcome_panel_levels) build_heatmap(res %>% filter(panel == pn), pn)
message(sprintf("\nDone. Results written to %s/", out_dir))
