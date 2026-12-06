# Carrier-adjusted sensitivity analysis for the HELIUS gene-outcome results
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: do the gene-outcome associations survive adjustment for the
# abundance of the taxa that carry the gene? A per-sample gene abundance rises
# either because carriers of that gene became more abundant, or because the
# function itself tracks the outcome. Adjusting for carrier-taxa abundance
# separates the two: an association that survives is not simply a taxon shift
# wearing the gene's name.
#
# Covers both exposures in one pass, since the carrier term is the shared and
# expensive part:
#   A  gene change    -> outcome change   (the design of script 8)
#   B  baseline gene  -> outcome change   (the design of script 3)
# Each is fitted with and without the carrier term on the identical
# complete-case sample, so any difference is adjustment and not a new subsample.
#
# Carrier taxa come from the GENUS catalogue, not the species one: species-level
# GTDB-to-MetaPhlAn name matching recovers only ~28% of carrier calls because
# most catalogue species carry GTDB sp<digits> placeholder names — see
# 11_carrier_catalogue_bridge_helius.R. At genus rank ~47% of carrier calls map.
#
# Two genes cannot be carrier-adjusted at all: betL passes the profiling layer's
# DIAMOND precision filter (0.962) but is excluded from the assembly layer by
# the HMM F1 rule, so it has no catalogue entry, and otsA_otsB_fused has no
# assembly-layer counterpart. That is the expected cost of letting each layer
# use the cutoff suited to its own classifier; both are reported unadjusted.
#
# Section 1: Paired cohort and gene panel (same construction as script 8)
# Section 2: Per-gene carrier-taxa abundance
# Section 3: Models, unadjusted vs carrier-adjusted

library(tidyverse)
library(ggthemes)
library(ggsci)

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")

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

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_helius_carrieradj")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_genes_detected <- 10
detect_thr         <- 0.10
covars             <- c("Age", "Sex")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PAIRED COHORT AND GENE PANEL
# ══════════════════════════════════════════════════════════════════════════════

clin <- helius_clinical() %>%
    mutate(MAP = (SBP + 2 * DBP) / 3,
           timepoint = factor(timepoint, levels = c("baseline", "follow-up")))

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

df <- clin %>% inner_join(genes_wide, by = "sampleID")

gene_mat_raw <- as.matrix(df[gene_cols_all]); gene_mat_raw[is.na(gene_mat_raw)] <- 0
df <- df[rowSums(gene_mat_raw > 0) >= min_genes_detected, ]

paired_ids <- df %>%
    group_by(ID) %>%
    filter(n() == 2, all(c("baseline", "follow-up") %in% as.character(timepoint))) %>%
    pull(ID) %>% unique()
df <- df %>% filter(ID %in% paired_ids)
cat(sprintf("Paired participants: %d\n", n_distinct(df$ID)))

gene_prev <- colSums(as.matrix(df[gene_cols_all]) > 0, na.rm = TRUE) / nrow(df)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]
cat(sprintf("Genes passing detection filter (>=%.0f%% of paired samples): %d\n",
            detect_thr * 100, length(gene_keep)))

# log10 with a per-gene pseudocount from both visits pooled, as in script 8
gene_mat <- as.matrix(df[gene_keep]); gene_mat[is.na(gene_mat)] <- 0
log_pseudo <- apply(gene_mat, 2, function(x) { nz <- x[x > 0]; if (length(nz)) min(nz) / 2 else NA_real_ })
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)
df <- bind_cols(df, as_tibble(log_mat))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-GENE CARRIER-TAXA ABUNDANCE
# ══════════════════════════════════════════════════════════════════════════════

abund   <- readRDS("data/HELIUS/shotgun_abundance.RDS")        # samples x species
taxtab  <- readRDS("data/HELIUS/shotgun_taxtable.RDS")         # species -> lineage

carriers_genus <- read.csv2("results/1_helius/1_annotation/saltgenes_assembly_helius/saltgene_carriers_genus.csv",
                            stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.)))) %>%
    filter(classifiable, carrier) %>%
    mutate(gen_norm = norm_genus(taxon))

species_genus <- tibble(species = colnames(abund)) %>%
    left_join(taxtab %>% transmute(species = Species, gen_norm = norm_genus(Genus)),
              by = "species")

# carrier abundance = summed relative abundance of every species whose genus is
# a carrier genus for that gene, per sample
carrier_abundance <- function(gene) {
    gset <- carriers_genus$gen_norm[carriers_genus$gene == gene]
    cols <- which(species_genus$gen_norm %in% gset)
    if (length(cols) == 0) return(NULL)
    tibble(sampleID = rownames(abund), carrier_ab = rowSums(abund[, cols, drop = FALSE], na.rm = TRUE),
           n_species = length(cols), n_genera = n_distinct(species_genus$gen_norm[cols]))
}

carrier_tab <- map_dfr(gene_keep, function(g) {
    ca <- carrier_abundance(g)
    if (is.null(ca)) return(NULL)
    ca %>% mutate(gene = g)
})

carrier_summary <- carrier_tab %>%
    distinct(gene, n_species, n_genera) %>%
    arrange(desc(n_genera))
write.csv2(carrier_summary, file.path(out_dir, "carrier_taxa_per_gene.csv"), row.names = FALSE)
cat(sprintf("\nCarrier taxa mapped for %d / %d genes\n", nrow(carrier_summary), length(gene_keep)))
print(as.data.frame(carrier_summary))

genes_modelled <- carrier_summary$gene

# log10 with one pseudocount across the whole carrier-abundance distribution
ca_pseudo <- min(carrier_tab$carrier_ab[carrier_tab$carrier_ab > 0], na.rm = TRUE) / 2
carrier_wide <- carrier_tab %>%
    mutate(log_ca = log10(carrier_ab + ca_pseudo)) %>%
    select(sampleID, gene, log_ca) %>%
    pivot_wider(names_from = gene, values_from = log_ca, names_prefix = "ca_")

df <- df %>% inner_join(carrier_wide, by = "sampleID")
cat(sprintf("Samples with both gene and carrier-abundance data: %d (participants %d)\n",
            nrow(df), n_distinct(df$ID)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: MODELS, UNADJUSTED VS CARRIER-ADJUSTED
# ══════════════════════════════════════════════════════════════════════════════

continuous_outcomes <- c("SBP", "DBP", "MAP", "BMI", "WHR", "HbA1c", "TC", "HDL", "LDL", "Trig")
binary_outcomes     <- c("HT_BPMed", "MetSyn", "DM")
# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
continuous_outcomes <- cohort_keep_outcomes(continuous_outcomes)
binary_outcomes     <- cohort_keep_outcomes(binary_outcomes)

outcome_cols        <- c(continuous_outcomes, binary_outcomes)
bp_outcomes         <- c("SBP", "DBP", "MAP")

base_w <- df %>% filter(timepoint == "baseline") %>%
    select(ID, all_of(covars), AntiHT, all_of(outcome_cols),
           starts_with("log_"), starts_with("ca_")) %>%
    rename_with(~ paste0("b_", .), -ID)
fup_w <- df %>% filter(timepoint == "follow-up") %>%
    select(ID, AntiHT, all_of(outcome_cols), starts_with("log_"), starts_with("ca_")) %>%
    rename_with(~ paste0("f_", .), -ID)
wide <- base_w %>% inner_join(fup_w, by = "ID")
cat(sprintf("Analysis sample: %d participants\n\n", nrow(wide)))

# Returns the key-term estimate from the same frame with and without the
# carrier terms, so the pair is directly comparable.
fit_pair <- function(w, gene, outcome, exposure, binary) {
    lg <- paste0("log_", gene); ca <- paste0("ca_", gene)
    d <- w %>%
        transmute(
            x        = if (exposure == "change") .data[[paste0("f_", lg)]] - .data[[paste0("b_", lg)]]
                       else .data[[paste0("b_", lg)]],
            x_base   = .data[[paste0("b_", lg)]],
            ca_base  = .data[[paste0("b_", ca)]],
            ca_delta = .data[[paste0("f_", ca)]] - .data[[paste0("b_", ca)]],
            y        = .data[[paste0("f_", outcome)]],
            y_base   = .data[[paste0("b_", outcome)]],
            Age = b_Age, Sex = b_Sex,
            b_AntiHT, f_AntiHT
        )
    if (binary) d <- d %>% filter(y_base == "No")
    if (outcome %in% bp_outcomes) d <- d %>% filter(b_AntiHT == "No", f_AntiHT == "No")
    d <- d %>% select(-b_AntiHT, -f_AntiHT) %>% drop_na()
    if (nrow(d) < 20) return(NULL)
    if (binary && n_distinct(d$y) < 2) return(NULL)

    # x_base is a covariate only for the change exposure (guards regression to
    # the mean); for the baseline exposure it IS x.
    base_terms <- if (exposure == "change") "x + x_base" else "x"
    y_term     <- if (binary) "" else " + y_base"
    rhs_un  <- paste0(base_terms, y_term, " + Age + Sex")
    rhs_adj <- paste0(rhs_un, " + ca_base", if (exposure == "change") " + ca_delta" else "")

    grab <- function(rhs) {
        f <- as.formula(paste("y ~", rhs))
        fit <- tryCatch(if (binary) glm(f, data = d, family = binomial) else lm(f, data = d),
                        error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        ct <- summary(fit)$coefficients
        pc <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
        if (!"x" %in% rownames(ct) || !pc %in% colnames(ct)) return(NULL)
        c(est = ct["x", "Estimate"], se = ct["x", "Std. Error"], p = ct["x", pc])
    }
    u <- grab(rhs_un); a <- grab(rhs_adj)
    if (is.null(u) || is.null(a)) return(NULL)

    tibble(gene = gene, outcome = outcome, exposure = exposure, n = nrow(d),
           est_unadj = round(u[["est"]], 4), se_unadj = round(u[["se"]], 4), p_unadj = round(u[["p"]], 5),
           est_adj   = round(a[["est"]], 4), se_adj   = round(a[["se"]], 4), p_adj   = round(a[["p"]], 5),
           pct_attenuation = round(100 * (1 - a[["est"]] / u[["est"]]), 1))
}

grid <- expand_grid(gene = genes_modelled, outcome = outcome_cols, exposure = c("change", "baseline"))
res <- pmap_dfr(grid, function(gene, outcome, exposure)
    fit_pair(wide, gene, outcome, exposure, binary = outcome %in% binary_outcomes))

res <- res %>%
    group_by(outcome, exposure) %>%
    mutate(q_unadj = p.adjust(p_unadj, method = "fdr"),
           q_adj   = p.adjust(p_adj,   method = "fdr")) %>%
    ungroup() %>%
    arrange(p_unadj)

write.csv2(res, file.path(out_dir, "carrieradj_all_results.csv"), row.names = FALSE)
cat(sprintf("Saved carrieradj_all_results.csv — %d gene x outcome x exposure comparisons\n", nrow(res)))
cat(sprintf("FDR-significant unadjusted: %d | still FDR-significant after carrier adjustment: %d\n",
            sum(res$q_unadj < 0.05), sum(res$q_unadj < 0.05 & res$q_adj < 0.05)))

survivors <- res %>% filter(q_unadj < 0.05) %>% arrange(q_unadj)
if (nrow(survivors) > 0) {
    cat("\n=== Associations that were FDR-significant before adjustment ===\n")
    print(as.data.frame(survivors %>%
        select(gene, outcome, exposure, n, est_unadj, p_unadj, q_unadj,
               est_adj, p_adj, q_adj, pct_attenuation)), digits = 3)
    write.csv2(survivors, file.path(out_dir, "carrieradj_survivors.csv"), row.names = FALSE)

    p_cmp <- survivors %>%
        mutate(lab = paste0(gene, " / ", outcome, " (", exposure, ")")) %>%
        pivot_longer(c(est_unadj, est_adj), names_to = "model", values_to = "estimate") %>%
        mutate(se = if_else(model == "est_unadj", se_unadj, se_adj),
               model = factor(if_else(model == "est_unadj", "unadjusted", "carrier-adjusted"),
                              levels = c("unadjusted", "carrier-adjusted"))) %>%
        ggplot(aes(x = estimate, y = lab, colour = model)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_linerange(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se),
                       position = position_dodge(width = 0.5)) +
        geom_point(size = 2.4, position = position_dodge(width = 0.5)) +
        scale_colour_manual(values = c(unadjusted = "grey45", `carrier-adjusted` = "#08306B"), name = "") +
        labs(x = "Estimate for the gene term", y = "",
             title = "Gene-outcome associations before and after carrier-taxa adjustment") +
        theme_Publication()
    ggsave(file.path(out_dir, "carrieradj_comparison.pdf"), p_cmp,
           width = 9, height = max(3, 0.5 * nrow(survivors) + 2))
    cat("Saved: carrieradj_comparison.pdf\n")
} else {
    cat("\nNo association was FDR-significant before adjustment — nothing to compare\n")
}
