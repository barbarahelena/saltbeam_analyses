# Robustness of the gene-change vs lipid-change signal — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# 8_saltgenes_change_outcome_change_helius.R finds most of its nominal hits on
# TC or LDL, all in the same direction. Coherence across correlated features and
# correlated outcomes is not independent evidence, so this script asks whether
# that pattern is one association counted many times, a generic compositional
# axis, or something specific. The gene set and the index gene are read from
# script 8's result file, so both follow the panel the refdb gives.
#
# Section 1: Outcome correlation structure — how many lipid axes are there
# Section 2: Gene correlation structure, PCA, effective number of tests
# Section 3: Negative control (galE, housekeeping, same normalisation)
# Section 4: Mutual adjustment among the lipid-associated genes
# Section 5: Confounders — statins, GGT, alcohol
# Section 6: Taxonomic axis — Enterobacteriaceae / Pseudomonadota as exposure
#
# Caveats on what is available: the osmo refdb carries no non-stress genes, so
# galE is the only negative control (murB is absent from the profile matrix).
# Statins are recorded at baseline only and GGT at follow-up only. There is no
# CRP, ALT/AST or ApoB, so inflammation and non-HDL cannot be tested here.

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

out_dir <- "results/1_helius/saltgenes_helius_lipid_robustness"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_genes_detected <- 10
detect_thr         <- 0.10
covars             <- c("Age", "Sex", "EthnicityTot")

# ── Cohort and panel, identical construction to script 8 ──────────────────────
clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3,
           timepoint = factor(timepoint, levels = c("baseline", "follow-up")))

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

df <- clin %>% inner_join(genes_wide, by = "sampleID")
gm <- as.matrix(df[gene_cols_all]); gm[is.na(gm)] <- 0
df <- df[rowSums(gm > 0) >= min_genes_detected, ]

paired_ids <- df %>% group_by(ID) %>%
    filter(n() == 2, all(c("baseline", "follow-up") %in% as.character(timepoint))) %>%
    pull(ID) %>% unique()
df <- df %>% filter(ID %in% paired_ids)

gene_prev <- colSums(as.matrix(df[gene_cols_all]) > 0, na.rm = TRUE) / nrow(df)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

gmat <- as.matrix(df[gene_keep]); gmat[is.na(gmat)] <- 0
ps <- apply(gmat, 2, function(x) { nz <- x[x > 0]; if (length(nz)) min(nz) / 2 else NA_real_ })
ps[is.na(ps)] <- min(ps, na.rm = TRUE)
lg <- log10(sweep(gmat, 2, ps, "+")); colnames(lg) <- paste0("log_", gene_keep)
df <- bind_cols(df, as_tibble(lg))

cat(sprintf("Paired participants: %d | genes: %d\n", n_distinct(df$ID), length(gene_keep)))

lipids <- c("TC", "LDL", "HDL", "Trig")
extra  <- c("Statins", "GGT", "Alcohol", "AlcCons")

base_w <- df %>% filter(timepoint == "baseline") %>%
    select(ID, all_of(covars), all_of(lipids), Statins, Alcohol, AlcCons, starts_with("log_")) %>%
    rename_with(~ paste0("b_", .), -ID)
fup_w <- df %>% filter(timepoint == "follow-up") %>%
    select(ID, all_of(lipids), GGT, Alcohol, AlcCons, starts_with("log_")) %>%
    rename_with(~ paste0("f_", .), -ID)
wide <- base_w %>% inner_join(fup_w, by = "ID")

for (g in gene_keep) wide[[paste0("d_", g)]] <- wide[[paste0("f_log_", g)]] - wide[[paste0("b_log_", g)]]

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: OUTCOME CORRELATION STRUCTURE
# ══════════════════════════════════════════════════════════════════════════════

lip_lvl <- wide %>% select(all_of(paste0("b_", lipids))) %>% drop_na()
lip_chg <- map_dfc(lipids, function(v)
    tibble(!!v := wide[[paste0("f_", v)]] - wide[[paste0("b_", v)]])) %>% drop_na()

cat("\n=== Lipid correlations, baseline levels (Pearson) ===\n")
print(round(cor(lip_lvl), 3))
cat("\n=== Lipid correlations, change scores ===\n")
print(round(cor(lip_chg), 3))

write.csv2(round(cor(lip_chg), 4), file.path(out_dir, "lipid_change_correlations.csv"))

# Effective number of independent tests (Cheverud-Nyholt): shrinks M toward 1
# as the features become collinear.
meff <- function(M) {
    ev <- eigen(cor(M), only.values = TRUE)$values
    m  <- ncol(M)
    1 + (m - 1) * (1 - var(ev) / m)
}
cat(sprintf("\nLipid change: %d measured, effective independent outcomes = %.2f\n",
            ncol(lip_chg), meff(lip_chg)))
cat(sprintf("TC/LDL change correlation: r = %.3f\n", cor(lip_chg$TC, lip_chg$LDL)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: GENE CORRELATION STRUCTURE, PCA, EFFECTIVE TESTS
# ══════════════════════════════════════════════════════════════════════════════

dmat <- wide %>% select(all_of(paste0("d_", gene_keep))) %>% drop_na() %>% as.matrix()
colnames(dmat) <- gene_keep

# the genes nominally associated with TC or LDL in script 8
res8 <- read.csv2("results/1_helius/saltgenes_helius_genechange/lm_all_results.csv",
                  stringsAsFactors = FALSE) %>%
    mutate(pval = as.numeric(as.character(pval)))
lipid_genes <- res8 %>% filter(outcome %in% c("TC", "LDL"), pval < 0.05) %>%
    pull(gene) %>% unique() %>% intersect(gene_keep)
cat(sprintf("\nGenes nominally associated with TC or LDL in script 8: %s\n",
            paste(lipid_genes, collapse = ", ")))

# Section 6's head-to-head needs one index gene. Take script 8's strongest
# TC/LDL hit instead of naming a gene here: the panel changes with the refdb
# (opuBB carried this signal under v8 and the v9 read-scale gate drops it as
# paralog-mixed), and a hardcoded name would quietly test the wrong gene.
index_gene <- res8 %>% filter(outcome %in% c("TC", "LDL"), gene %in% lipid_genes) %>%
    slice_min(pval, n = 1, with_ties = FALSE) %>% pull(gene)
cat(sprintf("Index gene for the head-to-head against the taxonomic axis: %s\n",
            index_gene))

cat("\n=== Correlation among those genes' change scores ===\n")
print(round(cor(dmat[, lipid_genes, drop = FALSE]), 3))
write.csv2(round(cor(dmat), 4), file.path(out_dir, "gene_change_correlations.csv"))

cat(sprintf("\nMean |r| among the lipid-associated genes: %.3f\n",
            mean(abs(cor(dmat[, lipid_genes])[upper.tri(cor(dmat[, lipid_genes]))]))))
cat(sprintf("Mean |r| across the whole panel:           %.3f\n",
            mean(abs(cor(dmat)[upper.tri(cor(dmat))]))))

pca <- prcomp(dmat, center = TRUE, scale. = TRUE)
vexp <- pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("\nPanel PCA: PC1 %.1f%% of variance, PC1-3 %.1f%%\n",
            100 * vexp[1], 100 * sum(vexp[1:3])))
cat(sprintf("Panel: %d genes, effective independent tests = %.2f\n", ncol(dmat), meff(dmat)))
cat(sprintf("Lipid-associated six: effective independent tests = %.2f\n",
            meff(dmat[, lipid_genes, drop = FALSE])))

pc_load <- tibble(gene = colnames(dmat), PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2]) %>%
    arrange(desc(abs(PC1)))
write.csv2(pc_load, file.path(out_dir, "panel_pca_loadings.csv"), row.names = FALSE)
cat("\nTop PC1 loadings:\n"); print(as.data.frame(head(pc_load, 10)), digits = 3)

# honest multiplicity: 21 nominal hits were counted against 286 tests, but the
# effective grid is much smaller
cat(sprintf("\nNominal FDR grid used in script 8: %d tests\n", nrow(res8)))
cat(sprintf("Effective grid (genes_eff x outcomes_eff, lipids only): %.1f\n",
            meff(dmat) * meff(lip_chg)))

# PC1 against lipid change, with the usual covariates
pc_df <- wide %>% drop_na(all_of(paste0("d_", gene_keep))) %>%
    mutate(PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pc_res <- map_dfr(lipids, function(oc) {
    d <- pc_df %>% transmute(y = .data[[paste0("f_", oc)]], y_base = .data[[paste0("b_", oc)]],
                             PC1, PC2, Age = b_Age, Sex = b_Sex, EthnicityTot = b_EthnicityTot) %>% drop_na()
    fit <- lm(y ~ PC1 + y_base + Age + Sex + EthnicityTot, data = d)
    ct <- summary(fit)$coefficients["PC1", ]
    tibble(outcome = oc, n = nrow(d), estimate = ct[["Estimate"]], se = ct[["Std. Error"]],
           pval = ct[["Pr(>|t|)"]])
})
write.csv2(pc_res, file.path(out_dir, "pc1_vs_lipids.csv"), row.names = FALSE)
cat("\n=== Panel PC1 vs lipid change ===\n"); print(as.data.frame(pc_res), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: NEGATIVE CONTROL
# ══════════════════════════════════════════════════════════════════════════════

neg_controls <- intersect(c("galE", "murB"), gene_keep)
cat(sprintf("\nNegative-control genes available in the panel: %s\n",
            if (length(neg_controls)) paste(neg_controls, collapse = ", ") else "NONE"))

fit_one <- function(w, gene, outcome, extra_rhs = "") {
    d <- w %>% transmute(x = .data[[paste0("d_", gene)]], x_base = .data[[paste0("b_log_", gene)]],
                         y = .data[[paste0("f_", outcome)]], y_base = .data[[paste0("b_", outcome)]],
                         Age = b_Age, Sex = b_Sex, EthnicityTot = b_EthnicityTot,
                         Statins = b_Statins, GGT = f_GGT, Alcohol = b_Alcohol, AlcCons = b_AlcCons) %>%
        drop_na(x, x_base, y, y_base, Age, Sex, EthnicityTot)
    rhs <- paste0("x + x_base + y_base + Age + Sex + EthnicityTot", extra_rhs)
    if (grepl("Statins", extra_rhs)) d <- d %>% drop_na(Statins)
    if (grepl("GGT", extra_rhs))     d <- d %>% drop_na(GGT)
    if (grepl("Alcohol|AlcCons", extra_rhs)) d <- d %>% drop_na(Alcohol, AlcCons)
    if (nrow(d) < 20) return(NULL)
    fit <- tryCatch(lm(as.formula(paste("y ~", rhs)), data = d), error = function(e) NULL)
    if (is.null(fit) || !"x" %in% rownames(summary(fit)$coefficients)) return(NULL)
    ct <- summary(fit)$coefficients["x", ]
    tibble(gene = gene, outcome = outcome, n = nrow(d), estimate = ct[["Estimate"]],
           se = ct[["Std. Error"]], pval = ct[["Pr(>|t|)"]])
}

neg_res <- map_dfr(neg_controls, function(g) map_dfr(lipids, function(o) fit_one(wide, g, o)))
write.csv2(neg_res, file.path(out_dir, "negative_control_genes.csv"), row.names = FALSE)
cat("=== Negative control vs lipid change ===\n"); print(as.data.frame(neg_res), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: MUTUAL ADJUSTMENT
# ══════════════════════════════════════════════════════════════════════════════

mutual <- map_dfr(c("TC", "LDL"), function(oc) {
    d <- wide %>%
        transmute(across(all_of(paste0("d_", lipid_genes))),
                  across(all_of(paste0("b_log_", lipid_genes))),
                  y = .data[[paste0("f_", oc)]], y_base = .data[[paste0("b_", oc)]],
                  Age = b_Age, Sex = b_Sex, EthnicityTot = b_EthnicityTot) %>% drop_na()
    rhs <- paste(c(paste0("d_", lipid_genes), paste0("b_log_", lipid_genes),
                   "y_base", "Age", "Sex", "EthnicityTot"), collapse = " + ")
    fit <- lm(as.formula(paste("y ~", rhs)), data = d)
    ct  <- summary(fit)$coefficients
    map_dfr(lipid_genes, function(g) {
        rn <- paste0("d_", g)
        if (!rn %in% rownames(ct)) return(NULL)
        tibble(outcome = oc, gene = g, n = nrow(d),
               estimate = ct[rn, "Estimate"], se = ct[rn, "Std. Error"], pval = ct[rn, "Pr(>|t|)"])
    })
})
write.csv2(mutual, file.path(out_dir, "mutual_adjustment.csv"), row.names = FALSE)
cat("\n=== All lipid-associated genes in one model (mutually adjusted) ===\n")
print(as.data.frame(mutual %>% arrange(outcome, pval)), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: CONFOUNDERS
# ══════════════════════════════════════════════════════════════════════════════

conf_specs <- list(
    `base model`      = "",
    `+ statins (base)`= " + Statins",
    `+ GGT (fup)`     = " + GGT",
    `+ alcohol`       = " + Alcohol + AlcCons",
    `+ all three`     = " + Statins + GGT + Alcohol + AlcCons"
)
conf_res <- map_dfr(names(conf_specs), function(lab)
    map_dfr(lipid_genes, function(g)
        map_dfr(c("TC", "LDL"), function(o) {
            r <- fit_one(wide, g, o, conf_specs[[lab]])
            if (is.null(r)) return(NULL)
            r %>% mutate(model = lab)
        })))
write.csv2(conf_res, file.path(out_dir, "confounder_adjustment.csv"), row.names = FALSE)
cat("\n=== Confounder sensitivity (estimate for the gene change term) ===\n")
print(as.data.frame(conf_res %>%
    mutate(est_p = sprintf("%+.3f (p=%.3f, n=%d)", estimate, pval, n)) %>%
    select(gene, outcome, model, est_p) %>%
    pivot_wider(names_from = model, values_from = est_p)), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6: TAXONOMIC AXIS
# ══════════════════════════════════════════════════════════════════════════════

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")

grp_frac <- function(keep_species) {
    cols <- which(colnames(abund) %in% keep_species)
    if (!length(cols)) return(NULL)
    tibble(sampleID = rownames(abund), frac = rowSums(abund[, cols, drop = FALSE], na.rm = TRUE))
}
groups <- list(
    Enterobacteriaceae = taxtab$Species[taxtab$Family == "Enterobacteriaceae"],
    Pseudomonadota     = taxtab$Species[taxtab$Phylum %in% c("Pseudomonadota", "Proteobacteria")]
)

tax_res <- map_dfr(names(groups), function(gn) {
    gf <- grp_frac(groups[[gn]])
    if (is.null(gf)) return(NULL)
    pseudo <- min(gf$frac[gf$frac > 0], na.rm = TRUE) / 2
    gf <- gf %>% mutate(lf = log10(frac + pseudo))
    tx <- df %>% select(ID, sampleID, timepoint) %>% inner_join(gf, by = "sampleID") %>%
        select(ID, timepoint, lf) %>%
        pivot_wider(names_from = timepoint, values_from = lf, names_prefix = "tx_")
    w <- wide %>% inner_join(tx, by = "ID") %>%
        mutate(d_tax = `tx_follow-up` - tx_baseline)
    map_dfr(c("TC", "LDL"), function(oc) {
        d <- w %>% transmute(x = d_tax, x_base = tx_baseline,
                             y = .data[[paste0("f_", oc)]], y_base = .data[[paste0("b_", oc)]],
                             Age = b_Age, Sex = b_Sex, EthnicityTot = b_EthnicityTot) %>% drop_na()
        fit <- lm(y ~ x + x_base + y_base + Age + Sex + EthnicityTot, data = d)
        ct <- summary(fit)$coefficients["x", ]
        tibble(group = gn, outcome = oc, n = nrow(d), n_species = length(which(colnames(abund) %in% groups[[gn]])),
               estimate = ct[["Estimate"]], se = ct[["Std. Error"]], pval = ct[["Pr(>|t|)"]])
    })
})
write.csv2(tax_res, file.path(out_dir, "taxonomic_axis_vs_lipids.csv"), row.names = FALSE)
cat("\n=== Taxonomic group change as the exposure instead of a gene ===\n")
print(as.data.frame(tax_res), row.names = FALSE, digits = 3)

# carrier overlap across the lipid-associated genes, from the genus catalogue
cg <- read.csv2("results/1_helius/saltgenes_assembly_helius/saltgene_carriers_genus.csv",
                stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier), ~ as.logical(as.character(.)))) %>%
    filter(classifiable, carrier, gene %in% lipid_genes)
if (nrow(cg) > 0) {
    ov <- cg %>% count(taxon, name = "n_genes_carried") %>% count(n_genes_carried)
    cat("\n=== Carrier-genus overlap across the lipid-associated genes ===\n")
    cat(sprintf("genes with a catalogue entry: %s\n", paste(sort(unique(cg$gene)), collapse = ", ")))
    print(as.data.frame(ov), row.names = FALSE)
} else {
    cat("\nNo catalogue entries for the lipid-associated genes — carrier overlap cannot be assessed\n")
}

# ── Does the gene signal survive the taxonomic axis, and vice versa? ──────────
# Enterobacteriaceae change is itself associated with lipid change (above), so
# it is the direct competing explanation: test both in one model.
ent <- grp_frac(groups$Enterobacteriaceae)
ent_pseudo <- min(ent$frac[ent$frac > 0], na.rm = TRUE) / 2
ent_w <- df %>% select(ID, sampleID, timepoint) %>%
    inner_join(ent %>% mutate(lf = log10(frac + ent_pseudo)), by = "sampleID") %>%
    select(ID, timepoint, lf) %>%
    pivot_wider(names_from = timepoint, values_from = lf, names_prefix = "ent_")

w2 <- wide %>% inner_join(ent_w, by = "ID") %>%
    mutate(d_ent = `ent_follow-up` - ent_baseline)

cat(sprintf("\ncorrelation of d_%s with d_Enterobacteriaceae: r = %.3f\n", index_gene,
            cor(w2[[paste0("d_", index_gene)]], w2$d_ent, use = "complete.obs")))

head_to_head <- map_dfr(c("TC", "LDL"), function(oc) {
    d <- w2 %>% transmute(x = .data[[paste0("d_", index_gene)]],
                          x_base = .data[[paste0("b_log_", index_gene)]],
                          d_ent, ent_base = ent_baseline,
                          y = .data[[paste0("f_", oc)]], y_base = .data[[paste0("b_", oc)]],
                          Age = b_Age, Sex = b_Sex, EthnicityTot = b_EthnicityTot) %>% drop_na()
    grab <- function(rhs, term) {
        fit <- lm(as.formula(paste("y ~", rhs)), data = d)
        ct <- summary(fit)$coefficients
        if (!term %in% rownames(ct)) return(NULL)
        tibble(estimate = ct[term, "Estimate"], se = ct[term, "Std. Error"], pval = ct[term, "Pr(>|t|)"])
    }
    cov0 <- "y_base + Age + Sex + EthnicityTot"
    bind_rows(
        grab(paste("x + x_base", cov0, sep = " + "), "x") %>% mutate(term = index_gene, model = "alone"),
        grab(paste("d_ent + ent_base", cov0, sep = " + "), "d_ent") %>% mutate(term = "Enterobacteriaceae", model = "alone"),
        grab(paste("x + x_base + d_ent + ent_base", cov0, sep = " + "), "x") %>% mutate(term = index_gene, model = "both"),
        grab(paste("x + x_base + d_ent + ent_base", cov0, sep = " + "), "d_ent") %>% mutate(term = "Enterobacteriaceae", model = "both")
    ) %>% mutate(outcome = oc, n = nrow(d))
})
write.csv2(head_to_head, file.path(out_dir, "index_gene_vs_enterobacteriaceae.csv"), row.names = FALSE)
cat(sprintf("\n=== %s vs the Enterobacteriaceae axis, alone and together ===\n", index_gene))
print(as.data.frame(head_to_head %>% select(outcome, term, model, n, estimate, se, pval) %>%
    arrange(outcome, term, model)), row.names = FALSE, digits = 3)
