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
# Section 3: Control exposure — community genome size, not a gene
# Section 4: Mutual adjustment among the lipid-associated genes
# Section 5: Treatment handling; confounders — GGT, alcohol
# Section 6: Taxonomic axis — Enterobacteriaceae / Pseudomonadota as exposure
#
# Caveats on what is available: the osmo refdb carries no non-stress genes, so
# No gene is a control: see Section 3.
# Lipid models exclude anyone on lipid-lowering drugs (LLD) at either visit, as
# in script 8; Section 5 sets that against adjusting for LLD at both visits.
# GGT is recorded at follow-up only. There is no
# CRP, ALT/AST or ApoB, so inflammation and non-HDL cannot be tested here.

library(tidyverse)
library(ggthemes)
library(ggsci)

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")
source("scripts/genome_size_controls.R")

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

out_dir <- "results/1_helius/2_profiling/saltgenes_helius_lipid_robustness"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_genes_detected <- 10
detect_thr         <- 0.10
covars             <- c("Age", "Sex")

# ── Cohort and panel, identical construction to script 8 ──────────────────────
clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3,
           timepoint = factor(timepoint, levels = c("baseline", "follow-up")))

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)

# Section 3's control is galE, which the omnipresence filter removes from the
# panel. Carry it alongside as a control column only: it is normalised the same
# way but never enters gene_keep, so it stays out of the PCA, the effective
# number of tests and the mutual-adjustment model.
neg_cols <- intersect(omnipresent_negative_controls, genes_in_matrix)
cat(sprintf("Negative-control columns carried outside the panel: %s\n",
            if (length(neg_cols)) paste(neg_cols, collapse = ", ") else "NONE"))

genes_wide <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all, neg_cols)))

df <- clin %>% inner_join(genes_wide, by = "sampleID")
gm <- as.matrix(df[gene_cols_all]); gm[is.na(gm)] <- 0
df <- df[rowSums(gm > 0) >= min_genes_detected, ]

paired_ids <- df %>% group_by(ID) %>%
    filter(n() == 2, all(c("baseline", "follow-up") %in% as.character(timepoint))) %>%
    pull(ID) %>% unique()
df <- df %>% filter(ID %in% paired_ids)

gene_prev <- colSums(as.matrix(df[gene_cols_all]) > 0, na.rm = TRUE) / nrow(df)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

# Panel genes plus the carried controls, so both get the same pseudocount and
# log transform. gene_keep alone defines the panel downstream.
log_cols <- c(gene_keep, neg_cols)
gmat <- as.matrix(df[log_cols]); gmat[is.na(gmat)] <- 0
ps <- apply(gmat, 2, function(x) { nz <- x[x > 0]; if (length(nz)) min(nz) / 2 else NA_real_ })
ps[is.na(ps)] <- min(ps, na.rm = TRUE)
lg <- log10(sweep(gmat, 2, ps, "+")); colnames(lg) <- paste0("log_", log_cols)
df <- bind_cols(df, as_tibble(lg))

cat(sprintf("Paired participants: %d | genes: %d\n", n_distinct(df$ID), length(gene_keep)))

lipids <- c("TC", "LDL", "HDL", "Trig")

base_w <- df %>% filter(timepoint == "baseline") %>%
    select(ID, all_of(covars), all_of(lipids), LLD, Alcohol, AlcCons, starts_with("log_")) %>%
    rename_with(~ paste0("b_", .), -ID)
fup_w <- df %>% filter(timepoint == "follow-up") %>%
    select(ID, all_of(lipids), LLD, GGT, Alcohol, AlcCons, starts_with("log_")) %>%
    rename_with(~ paste0("f_", .), -ID)
wide_all <- base_w %>% inner_join(fup_w, by = "ID")

for (g in log_cols) wide_all[[paste0("d_", g)]] <- wide_all[[paste0("f_log_", g)]] - wide_all[[paste0("b_log_", g)]]

# Starting a lipid-lowering drug between visits lowers LDL by about 1.5 mmol/L,
# so every section works on the participants untreated at both visits.
# wide_all is kept for Section 5's comparison of the two treatment handlings.
wide <- wide_all %>% filter(b_LLD == "No", f_LLD == "No")
cat(sprintf("Off lipid-lowering drugs at both visits: %d of %d paired participants\n",
            nrow(wide), nrow(wide_all)))
print(table(baseline = wide_all$b_LLD, follow_up = wide_all$f_LLD))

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
res8 <- read.csv2("results/1_helius/2_profiling/saltgenes_helius_genechange/lm_all_results.csv",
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

lg_cor <- cor(dmat[, lipid_genes, drop = FALSE])
cat(sprintf("\nMean |r| among the lipid-associated genes: %s\n",
            if (length(lipid_genes) > 1) sprintf("%.3f", mean(abs(lg_cor[upper.tri(lg_cor)])))
            else "n/a (one gene)"))
cat(sprintf("Mean |r| across the whole panel:           %.3f\n",
            mean(abs(cor(dmat)[upper.tri(cor(dmat))]))))

pca <- prcomp(dmat, center = TRUE, scale. = TRUE)
vexp <- pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("\nPanel PCA: PC1 %.1f%% of variance, PC1-3 %.1f%%\n",
            100 * vexp[1], 100 * sum(vexp[1:3])))
cat(sprintf("Panel: %d genes, effective independent tests = %.2f\n", ncol(dmat), meff(dmat)))
if (length(lipid_genes) > 1) cat(sprintf("Lipid-associated genes: effective independent tests = %.2f\n",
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
                             PC1, PC2, Age = b_Age, Sex = b_Sex) %>% drop_na()
    fit <- lm(y ~ PC1 + y_base + Age + Sex, data = d)
    ct <- summary(fit)$coefficients["PC1", ]
    tibble(outcome = oc, n = nrow(d), estimate = ct[["Estimate"]], se = ct[["Std. Error"]],
           pval = ct[["Pr(>|t|)"]])
})
write.csv2(pc_res, file.path(out_dir, "pc1_vs_lipids.csv"), row.names = FALSE)
cat("\n=== Panel PC1 vs lipid change ===\n"); print(as.data.frame(pc_res), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: NEGATIVE CONTROL
# ══════════════════════════════════════════════════════════════════════════════

# NO GENE IS THE CONTROL HERE ANY MORE. galE and murB held this role on the
# reading that they are housekeeping; they are in the panel because the
# galE/murB/mazG combination is reported to induce osmoadaptation. The control
# is community average genome size: a shift toward larger genomes dilutes every
# family's RPM at once, which is exactly the artefact a control has to catch.
ags_w <- community_genome_size(quiet = TRUE) %>% select(sampleID, log_ags)
ags_wide <- df %>% select(ID, sampleID, timepoint) %>%
    inner_join(ags_w, by = "sampleID") %>%
    select(ID, timepoint, log_ags) %>%
    pivot_wider(names_from = timepoint, values_from = log_ags, names_prefix = "ags_")

wide <- wide %>% inner_join(ags_wide, by = "ID") %>%
    mutate(d_ags = `ags_follow-up` - ags_baseline, b_log_ags = ags_baseline)

neg_res <- map_dfr(lipids, function(oc) {
    d <- wide %>% transmute(x = d_ags, x_base = b_log_ags,
                            y = .data[[paste0("f_", oc)]],
                            y_base = .data[[paste0("b_", oc)]],
                            Age = b_Age, Sex = b_Sex) %>% drop_na()
    fit <- lm(y ~ x + x_base + y_base + Age + Sex, data = d)
    ct <- summary(fit)$coefficients["x", ]
    tibble(control = "community genome size", outcome = oc, n = nrow(d),
           estimate = ct[[1]], se = ct[[2]], pval = ct[[4]])
})
write.csv2(neg_res, file.path(out_dir, "genome_size_control.csv"), row.names = FALSE)
cat("\n=== Community genome size change as the control exposure ===\n")
print(as.data.frame(neg_res), row.names = FALSE, digits = 3)

neg_controls <- character(0)

fit_one <- function(w, gene, outcome, extra_rhs = "") {
    d <- w %>% transmute(x = .data[[paste0("d_", gene)]], x_base = .data[[paste0("b_log_", gene)]],
                         y = .data[[paste0("f_", outcome)]], y_base = .data[[paste0("b_", outcome)]],
                         Age = b_Age, Sex = b_Sex,
                         LLD_b = b_LLD, LLD_f = f_LLD,
                         GGT = f_GGT, Alcohol = b_Alcohol, AlcCons = b_AlcCons) %>%
        drop_na(x, x_base, y, y_base, Age, Sex)
    rhs <- paste0("x + x_base + y_base + Age + Sex", extra_rhs)
    if (grepl("LLD", extra_rhs))     d <- d %>% drop_na(LLD_b, LLD_f)
    if (grepl("GGT", extra_rhs))     d <- d %>% drop_na(GGT)
    if (grepl("Alcohol|AlcCons", extra_rhs)) d <- d %>% drop_na(Alcohol, AlcCons)
    if (nrow(d) < 20) return(NULL)
    fit <- tryCatch(lm(as.formula(paste("y ~", rhs)), data = d), error = function(e) NULL)
    if (is.null(fit) || !"x" %in% rownames(summary(fit)$coefficients)) return(NULL)
    ct <- summary(fit)$coefficients["x", ]
    tibble(gene = gene, outcome = outcome, n = nrow(d), estimate = ct[["Estimate"]],
           se = ct[["Std. Error"]], pval = ct[["Pr(>|t|)"]])
}


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: MUTUAL ADJUSTMENT
# ══════════════════════════════════════════════════════════════════════════════

mutual <- map_dfr(c("TC", "LDL"), function(oc) {
    d <- wide %>%
        transmute(across(all_of(paste0("d_", lipid_genes))),
                  across(all_of(paste0("b_log_", lipid_genes))),
                  y = .data[[paste0("f_", oc)]], y_base = .data[[paste0("b_", oc)]],
                  Age = b_Age, Sex = b_Sex) %>% drop_na()
    rhs <- paste(c(paste0("d_", lipid_genes), paste0("b_log_", lipid_genes),
                   "y_base", "Age", "Sex"), collapse = " + ")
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

# Treatment handling: the exclusion every other section uses, set against
# keeping everyone with LLD at both visits as covariates (which encodes starting
# and stopping), and against ignoring treatment, which is what this section
# used to fit.
treat_specs <- list(
    `LLD at either visit excluded` = list(w = wide,     rhs = ""),
    `all, + LLD both visits`       = list(w = wide_all, rhs = " + LLD_b + LLD_f"),
    `all, treatment ignored`       = list(w = wide_all, rhs = "")
)
# The confounders are fitted on the untreated, like everything else.
conf_specs <- list(
    `+ GGT (fup)`  = " + GGT",
    `+ alcohol`    = " + Alcohol + AlcCons",
    `+ both`       = " + GGT + Alcohol + AlcCons"
)
specs5 <- c(treat_specs,
            map(conf_specs, ~ list(w = wide, rhs = .x)))
conf_res <- map_dfr(names(specs5), function(lab)
    map_dfr(lipid_genes, function(g)
        map_dfr(c("TC", "LDL"), function(o) {
            r <- fit_one(specs5[[lab]]$w, g, o, specs5[[lab]]$rhs)
            if (is.null(r)) return(NULL)
            r %>% mutate(model = lab)
        })))
write.csv2(conf_res, file.path(out_dir, "confounder_adjustment.csv"), row.names = FALSE)
cat("\n=== Treatment handling and confounders (estimate for the gene change term) ===\n")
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
                             Age = b_Age, Sex = b_Sex) %>% drop_na()
        fit <- lm(y ~ x + x_base + y_base + Age + Sex, data = d)
        ct <- summary(fit)$coefficients["x", ]
        tibble(group = gn, outcome = oc, n = nrow(d), n_species = length(which(colnames(abund) %in% groups[[gn]])),
               estimate = ct[["Estimate"]], se = ct[["Std. Error"]], pval = ct[["Pr(>|t|)"]])
    })
})
write.csv2(tax_res, file.path(out_dir, "taxonomic_axis_vs_lipids.csv"), row.names = FALSE)
cat("\n=== Taxonomic group change as the exposure instead of a gene ===\n")
print(as.data.frame(tax_res), row.names = FALSE, digits = 3)

# carrier overlap across the lipid-associated genes, from the genus catalogue
cg <- read.csv2("results/1_helius/1_annotation/saltgenes_assembly_helius/saltgene_carriers_genus.csv",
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
                          Age = b_Age, Sex = b_Sex) %>% drop_na()
    grab <- function(rhs, term) {
        fit <- lm(as.formula(paste("y ~", rhs)), data = d)
        ct <- summary(fit)$coefficients
        if (!term %in% rownames(ct)) return(NULL)
        tibble(estimate = ct[term, "Estimate"], se = ct[term, "Std. Error"], pval = ct[term, "Pr(>|t|)"])
    }
    cov0 <- "y_base + Age + Sex"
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
