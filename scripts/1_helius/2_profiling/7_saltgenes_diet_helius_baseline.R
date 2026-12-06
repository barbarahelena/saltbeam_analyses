# Baseline diet vs osmoadaptation gene profiles — HELIUS baseline
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: cross-sectionally at baseline, is habitual diet — in particular
# sodium, but also the wider nutrient pattern — associated with the
# abundance of gut microbial osmoadaptation genes?
#
# Data: HELIUS FFQ nutrients at baseline (Dutch + Surinamese participants
# only; sodium available for a subset). No food-item / food-group data, so
# "dietary pattern" here means nutrient-based patterns, not food-based
# patterns or diet scores. BEAM diet data are not used — a different
# instrument and population, too different to combine.
#
# Diet exposures — energy-adjusted by the nutrient-density method:
#   energy_kcal  = total energy (kcal/d)
#   protein_pE, animprot_pE, fat_pE, satfat_pE, mufa_pE, pufa_pE, carb_pE
#                = % of energy (4 kcal/g protein/carbohydrate, 9 kcal/g fat)
#   fibre_d      = fibre, g/1000 kcal
#   sodium_d     = sodium, mg/1000 kcal
#   PC1, PC2, …  = nutrient patterns, modelled and reported but kept out of
#                  the gene heatmaps (see heatmap_exposures): PCA on the
#                  scaled energy-adjusted
#                  macronutrients + fibre (sodium left out so the PCA is not
#                  limited to the sodium subset; it is tested on its own).
#                  PCs with eigenvalue > 1 are kept (at least 2).
# Implausible energy reporters are excluded (Willett: women 500–3500, men
# 800–4000 kcal/d).
#
# Gene profile: same near-empty-profile drop, >=10% detection filter and
# per-gene log10 transform (pseudocount = half the gene's smallest non-zero
# value) as 1a_saltgenes_outcomes_helius_baseline.R, re-derived within the
# analysed (diet + gene profile) sample.
#   gene_load     = log10(summed RPKM across panel + pseudocount)
#   gene_richness = number of panel genes detected (>0)
# (same definitions as 3_saltbeam/6_bp_saltgenes_load.R)
#
# Models: lm(gene_outcome ~ diet_z [+ covariates]), diet_z per SD
#   unadjusted: no covariates
#   adjusted:   Age + Sex + Ethnicity + PPI + BMI (fully adjusted; main model)
#   Both are fit on the same complete-case sample (all covariates non-
#   missing), so any difference between them is attributable to adjustment,
#   not a different subsample (same convention as 1a).
# FDR: per model x exposure across genes; gene_load / gene_richness per
#   model x outcome across exposures.
# PERMANOVA: whole log10 gene profile (Euclidean) ~ [covariates +] diet_z,
#   marginal test of the diet term, per model.
#
# Subgroup analysis — Dutch vs South-Asian Surinamese (SAS; the only two
# ethnic groups with FFQ data in this sample, all Surinamese here are SAS):
#   Ethnicity is mostly upstream of diet, but also drives the gene profile
#   through non-diet routes, so between-group diet contrasts are confounded.
#   Within-group models show whether a diet association holds among people
#   of the same ethnicity. HELIUS used ethnic-specific FFQs, which is another
#   reason to prefer within-group contrasts.
#   model  = lm(y ~ diet_z + Age + Sex + PPI + BMI) within each group, diet_z
#            standardised within group
#   p_interaction = diet_z x Ethnicity term in the pooled fully adjusted
#            model (low power — ~110 per group, ~85 for sodium)
#   FDR per group x exposure across genes (summary outcomes per group x
#   outcome across exposures).

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(vegan)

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

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

out_dir <- "results/1_helius/2_profiling/saltgenes_diet_helius_baseline"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1234)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD DIET + COVARIATES
# ══════════════════════════════════════════════════════════════════════════════

diet <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline", !is.na(TotalCalories)) %>%
    transmute(
        ID, sampleID, Age, Sex, Ethnicity = droplevels(Ethnicity), PPI, BMI,
        energy_kcal = TotalCalories,
        protein_pE  = 4 * Protein        / TotalCalories * 100,
        animprot_pE = 4 * Protein_animal / TotalCalories * 100,
        fat_pE      = 9 * FattyAcids     / TotalCalories * 100,
        satfat_pE   = 9 * SatFat         / TotalCalories * 100,
        mufa_pE     = 9 * MonoUnsatFat   / TotalCalories * 100,
        pufa_pE     = 9 * PolyUnsatFat   / TotalCalories * 100,
        carb_pE     = 4 * Carbohydrates  / TotalCalories * 100,
        fibre_d     = Fiber / (TotalCalories / 1000),
        sodium_mg   = Sodium_g * 1000,
        sodium_d    = sodium_mg / (TotalCalories / 1000),
        energy_ok   = case_when(
            Sex == "Female" ~ between(TotalCalories, 500, 3500),
            Sex == "Male"   ~ between(TotalCalories, 800, 4000),
            TRUE            ~ FALSE
        )
    )

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — GENE PROFILES
# ══════════════════════════════════════════════════════════════════════════════

genes_wide <- read_profile_counts("HELIUS", long = FALSE)

genes_in_matrix <- setdiff(names(genes_wide), "sampleID")
gene_cols_all   <- profile_gene_gate(genes_in_matrix)
genes_wide      <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))
genes_wide[gene_cols_all][is.na(genes_wide[gene_cols_all])] <- 0

df <- diet %>% inner_join(genes_wide, by = "sampleID")
cat(sprintf("Baseline participants with FFQ + gene profile: %d\n", nrow(df)))
cat(sprintf("Implausible energy reporters excluded: %d\n", sum(!df$energy_ok)))
df <- df %>% filter(energy_ok) %>% select(-energy_ok)

# ── Drop near-empty gene profiles (same rule as 1a) ────────────────────────────
min_genes_detected <- 10
richness_all <- rowSums(as.matrix(df[gene_cols_all]) > 0)
if (any(richness_all < min_genes_detected)) {
    cat(sprintf("Dropping %d sample(s) with <%d/%d genes detected: %s\n",
                sum(richness_all < min_genes_detected), min_genes_detected, length(gene_cols_all),
                paste(df$sampleID[richness_all < min_genes_detected], collapse = ", ")))
    df <- df[richness_all >= min_genes_detected, ]
}
cat(sprintf("Analysed participants: %d (PPI users: %d; with FFQ sodium: %d)\n",
            nrow(df), sum(df$PPI == "Yes"), sum(!is.na(df$sodium_d))))

# ── Gene prevalence filter — within analysed samples ───────────────────────────
detect_thr <- 0.10
gene_prev <- colMeans(as.matrix(df[gene_cols_all]) > 0)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]

cat(sprintf("Genes passing detection filter (>=%.0f%% of samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))
cat("Dropped: ", paste(setdiff(gene_cols_all, gene_keep), collapse = ", "), "\n")

# ── log10 transform, gene load, gene richness ──────────────────────────────────
gene_mat <- as.matrix(df[gene_keep])
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)

load_raw <- rowSums(gene_mat)
df <- df %>%
    select(-all_of(gene_cols_all)) %>%
    bind_cols(as_tibble(log_mat)) %>%
    mutate(gene_load     = log10(load_raw + min(load_raw[load_raw > 0]) / 2),
           gene_richness = rowSums(gene_mat > 0))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — NUTRIENT PATTERNS (PCA)
# ══════════════════════════════════════════════════════════════════════════════

nutrient_labels <- c(
    protein_pE  = "Protein (%E)",
    animprot_pE = "Animal protein (%E)",
    fat_pE      = "Fat (%E)",
    satfat_pE   = "Sat. fat (%E)",
    mufa_pE     = "MUFA (%E)",
    pufa_pE     = "PUFA (%E)",
    carb_pE     = "Carbohydrate (%E)",
    fibre_d     = "Fibre (g/1000 kcal)"
)
pca_vars <- names(nutrient_labels)

pca_df <- df %>% drop_na(all_of(pca_vars))
pca <- prcomp(pca_df[pca_vars], center = TRUE, scale. = TRUE)
eig <- pca$sdev^2
n_pc <- max(2, sum(eig > 1))
cat(sprintf("\nNutrient PCA (n = %d): eigenvalues %s -> keeping %d PC(s)\n",
            nrow(pca_df), paste(round(eig, 2), collapse = ", "), n_pc))

# Orient each PC so its largest loading is positive — the sign of a PC is
# arbitrary, this just makes the labels stable across reruns.
flip <- sign(apply(pca$rotation[, seq_len(n_pc), drop = FALSE], 2,
                   function(v) v[which.max(abs(v))]))
rot <- sweep(pca$rotation[, seq_len(n_pc), drop = FALSE], 2, flip, "*")
pc_names <- colnames(rot)
var_expl <- setNames(eig[seq_len(n_pc)] / sum(eig), pc_names)

scores <- sweep(pca$x[, seq_len(n_pc), drop = FALSE], 2, flip, "*")
df <- df %>% left_join(bind_cols(pca_df["sampleID"], as_tibble(scores)), by = "sampleID")

loadings <- as_tibble(rot, rownames = "nutrient")
write.csv2(
    bind_rows(loadings %>% mutate(across(all_of(pc_names), ~ round(.x, 3))),
              tibble(nutrient = "variance_explained", !!!as.list(round(var_expl, 3)))),
    file.path(out_dir, "pca_nutrient_loadings.csv"), row.names = FALSE
)

p_load <- loadings %>%
    pivot_longer(-nutrient, names_to = "PC", values_to = "loading") %>%
    mutate(nutrient = factor(nutrient, levels = rev(pca_vars))) %>%
    ggplot(aes(x = loading, y = nutrient, fill = loading > 0)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, colour = "grey40") +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
    scale_y_discrete(labels = nutrient_labels) +
    facet_wrap(~ PC, labeller = as_labeller(setNames(
        sprintf("%s (%.0f%%)", pc_names, 100 * var_expl), pc_names))) +
    labs(x = "Loading", y = "", title = "Nutrient patterns — HELIUS baseline PCA") +
    theme_Publication()
ggsave(file.path(out_dir, "pca_nutrient_loadings.pdf"), p_load,
       width = 3.5 * n_pc + 2.5, height = 4.5, device = cairo_pdf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — DESCRIPTIVES
# ══════════════════════════════════════════════════════════════════════════════

exposures <- c(
    energy_kcal = "Energy (kcal/d)",
    nutrient_labels,
    sodium_d    = "Sodium (mg/1000 kcal)",
    setNames(paste("Nutrient pattern", pc_names), pc_names)
)

desc <- df %>%
    select(Age, BMI, gene_load, gene_richness, all_of(names(exposures)), sodium_mg) %>%
    pivot_longer(everything(), names_to = "variable") %>%
    filter(!is.na(value)) %>%
    group_by(variable) %>%
    summarise(n = n(),
              median_iqr = sprintf("%.1f [%.1f–%.1f]", median(value),
                                   quantile(value, 0.25), quantile(value, 0.75)),
              .groups = "drop")
write.csv2(desc, file.path(out_dir, "descriptives_diet.csv"), row.names = FALSE)
print(desc, n = Inf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — MODELS
# ══════════════════════════════════════════════════════════════════════════════

gene_outcomes    <- paste0("log_", gene_keep)
summary_outcomes <- c("gene_load", "gene_richness")

covariates <- list(
    unadjusted = character(0),
    adjusted   = c("Age", "Sex", "Ethnicity", "PPI", "BMI")
)
all_covariates <- covariates$adjusted

# model: y ~ diet_z [+ covariates] ; key term: diet_z (per SD). Complete-case
# filter always on all covariates, so n matches across models.
fit_diet_model <- function(outcome, exposure, covars, d = df) {
    d$y <- d[[outcome]]
    d$x <- d[[exposure]]
    d   <- d %>% drop_na(y, x, all_of(all_covariates))
    if (nrow(d) < 20) return(NULL)
    d$x <- as.numeric(scale(d$x))
    # drop covariates constant in this subset (e.g. Ethnicity within a
    # subgroup, or PPI if no users in it)
    covars <- covars[vapply(covars, function(v) n_distinct(d[[v]]) > 1, logical(1))]

    fit <- tryCatch(lm(reformulate(c("x", covars), response = "y"), data = d),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ct <- summary(fit)$coefficients

    tibble(n = nrow(d), estimate = ct["x", "Estimate"], se = ct["x", "Std. Error"],
           pval = ct["x", "Pr(>|t|)"])
}

grid <- expand_grid(model = names(covariates), exposure = names(exposures),
                    outcome = c(summary_outcomes, gene_outcomes))

cat(sprintf("\nFitting %d models...\n", nrow(grid)))
res <- grid %>%
    mutate(fit = pmap(list(model, exposure, outcome), function(m, ex, oc)
        fit_diet_model(oc, ex, covariates[[m]]))) %>%
    unnest(fit) %>%
    mutate(outcome_type = if_else(outcome %in% summary_outcomes, "summary", "gene"),
           gene = str_remove(outcome, "^log_"))

res <- bind_rows(
    res %>% filter(outcome_type == "gene") %>% group_by(model, exposure),
    res %>% filter(outcome_type == "summary") %>% group_by(model, outcome)
) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(ci_low  = round(estimate - 1.96 * se, 4),
           ci_high = round(estimate + 1.96 * se, 4),
           estimate = round(estimate, 4), se = round(se, 4),
           pval = round(pval, 5), qval = round(qval, 5),
           sig = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                           pval < 0.05 ~ "*", TRUE ~ "")) %>%
    select(model, exposure, outcome, outcome_type, gene, n, estimate, se,
           ci_low, ci_high, pval, qval, sig) %>%
    arrange(model, outcome_type, exposure, pval)

write.csv2(res, file.path(out_dir, "lm_diet_saltgenes_all_results.csv"), row.names = FALSE)

for (m in names(covariates)) {
    r <- res %>% filter(model == m, outcome_type == "gene")
    cat(sprintf("[%s] gene x diet tests: %d | p < 0.05: %d | q < 0.05: %d\n",
                m, nrow(r), sum(r$pval < 0.05), sum(r$qval < 0.05)))
}
cat("\nGene-level hits, q < 0.10 (either model):\n")
print(res %>% filter(outcome_type == "gene") %>%
          group_by(exposure, gene) %>% filter(any(qval < 0.10)) %>% ungroup() %>%
          select(model, exposure, gene, n, estimate, ci_low, ci_high, pval, qval) %>%
          arrange(exposure, gene, desc(model)), n = Inf)
cat("\nGene load / richness:\n")
print(res %>% filter(outcome_type == "summary") %>%
          select(model, exposure, outcome, n, estimate, ci_low, ci_high, pval, qval) %>%
          arrange(outcome, exposure, desc(model)), n = Inf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — PERMANOVA (WHOLE GENE PROFILE)
# ══════════════════════════════════════════════════════════════════════════════

run_permanova <- function(exposure, model) {
    covars <- covariates[[model]]
    d <- df %>% drop_na(all_of(c(exposure, all_covariates)))
    d$x <- as.numeric(scale(d[[exposure]]))
    dm <- dist(as.matrix(d[gene_outcomes]))
    a <- adonis2(reformulate(c(covars, "x"), response = "dm"), data = d,
                 by = "margin", permutations = 999)
    tibble(model = model, exposure = exposure, n = nrow(d),
           R2 = round(a["x", "R2"], 4), F = round(a["x", "F"], 3), pval = a["x", "Pr(>F)"])
}

cat("\nRunning PERMANOVA (999 permutations)...\n")
perm <- expand_grid(model = names(covariates), exposure = names(exposures)) %>%
    pmap(function(model, exposure) run_permanova(exposure, model)) %>%
    bind_rows() %>%
    group_by(model) %>%
    mutate(qval = round(p.adjust(pval, method = "fdr"), 4)) %>%
    ungroup()
write.csv2(perm, file.path(out_dir, "permanova_diet_saltgene_profile.csv"), row.names = FALSE)
print(perm, n = Inf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — SUBGROUP ANALYSIS: DUTCH vs SAS
# ══════════════════════════════════════════════════════════════════════════════

eth_labels <- c(Dutch = "Dutch", Surinamese = "SAS")
subgroup_covariates <- setdiff(covariates$adjusted, "Ethnicity")

print(df %>% count(Ethnicity, PPI) %>% pivot_wider(names_from = PPI, values_from = n,
                                                   names_prefix = "PPI_"))

# diet_z x Ethnicity interaction in the pooled fully adjusted model
interaction_p <- function(outcome, exposure) {
    d <- df
    d$y <- d[[outcome]]
    d$x <- d[[exposure]]
    d   <- d %>% drop_na(y, x, all_of(all_covariates))
    d$x <- as.numeric(scale(d$x))
    fit <- lm(reformulate(c("x * Ethnicity", subgroup_covariates), response = "y"), data = d)
    ct <- summary(fit)$coefficients
    ct[grep("^x:Ethnicity", rownames(ct)), "Pr(>|t|)"]
}

sub_grid <- expand_grid(subgroup = names(eth_labels), exposure = names(exposures),
                        outcome = c(summary_outcomes, gene_outcomes))

cat(sprintf("\nFitting %d subgroup models...\n", nrow(sub_grid)))
res_sub <- sub_grid %>%
    mutate(fit = pmap(list(subgroup, exposure, outcome), function(s, ex, oc)
        fit_diet_model(oc, ex, subgroup_covariates, d = df %>% filter(Ethnicity == s)))) %>%
    unnest(fit) %>%
    mutate(outcome_type = if_else(outcome %in% summary_outcomes, "summary", "gene"),
           gene = str_remove(outcome, "^log_"),
           subgroup = eth_labels[subgroup])

p_int <- expand_grid(exposure = names(exposures), outcome = c(summary_outcomes, gene_outcomes)) %>%
    mutate(p_interaction = round(map2_dbl(outcome, exposure, interaction_p), 5))

res_sub <- bind_rows(
    res_sub %>% filter(outcome_type == "gene") %>% group_by(subgroup, exposure),
    res_sub %>% filter(outcome_type == "summary") %>% group_by(subgroup, outcome)
) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    left_join(p_int, by = c("exposure", "outcome")) %>%
    mutate(ci_low  = round(estimate - 1.96 * se, 4),
           ci_high = round(estimate + 1.96 * se, 4),
           estimate = round(estimate, 4), se = round(se, 4),
           pval = round(pval, 5), qval = round(qval, 5),
           sig = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                           pval < 0.05 ~ "*", TRUE ~ "")) %>%
    select(subgroup, exposure, outcome, outcome_type, gene, n, estimate, se,
           ci_low, ci_high, pval, qval, sig, p_interaction) %>%
    arrange(subgroup, outcome_type, exposure, pval)

write.csv2(res_sub, file.path(out_dir, "lm_diet_saltgenes_by_ethnicity.csv"), row.names = FALSE)

for (s in eth_labels) {
    r <- res_sub %>% filter(subgroup == s, outcome_type == "gene")
    cat(sprintf("[%s] n = %d | gene x diet tests: %d | p < 0.05: %d | q < 0.05: %d\n",
                s, max(r$n), nrow(r), sum(r$pval < 0.05), sum(r$qval < 0.05)))
}
cat(sprintf("Interaction diet x ethnicity, gene outcomes: p < 0.05 in %d / %d\n",
            sum(p_int$p_interaction[p_int$outcome %in% gene_outcomes] < 0.05),
            sum(p_int$outcome %in% gene_outcomes)))
cat("\nSubgroup gene-level hits (q < 0.10 in either group):\n")
print(res_sub %>% filter(outcome_type == "gene") %>%
          group_by(exposure, gene) %>% filter(any(qval < 0.10)) %>% ungroup() %>%
          select(subgroup, exposure, gene, n, estimate, pval, qval, p_interaction) %>%
          arrange(exposure, gene, subgroup), n = Inf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 8 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════

# Same plotting exclusions as 1c_saltgenes_outcomes_helius_heatmap.R (genes
# carried by essentially one phylum / overlapping fused ORF call). Model fits
# and CSVs above are untouched.
exclude_genes <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused")
signed_logp_cap <- 8
model_labels <- c(unadjusted = "Unadjusted", adjusted = "Fully adjusted")

# The nutrient-pattern PCs are left out of the gene heatmaps. A PC column is a
# weighted blend of the macronutrient columns beside it, so a cell under PC1
# restates the fat/carbohydrate cells in the same row and reads as an extra
# independent exposure when it is not one. The patterns are still computed and
# modelled: see pca_nutrient_loadings.pdf for what each PC is, and
# lm_diet_all_results.csv for their coefficients.
#
# This changes no q-value. FDR here runs across genes within one model x
# exposure, so dropping whole exposure columns leaves every remaining
# exposure's correction exactly as it was.
heatmap_exposures <- exposures[!names(exposures) %in% pc_names]

add_signed_logp <- function(r) {
    r %>%
        filter(outcome_type == "gene", !gene %in% exclude_genes,
               !exposure %in% pc_names) %>%
        mutate(signed_logp = pmax(pmin(sign(estimate) * -log10(pmax(pval, 1e-300)),
                                       signed_logp_cap), -signed_logp_cap),
               exposure = factor(exposure, levels = names(heatmap_exposures)))
}

# ── Heatmap: gene x diet exposure, unadjusted vs fully adjusted ────────────────
# Gene order from clustering the fully adjusted association profile, reused
# for the subgroup heatmap so rows line up across figures.
hm <- add_signed_logp(res) %>%
    mutate(panel = factor(model_labels[model], levels = model_labels))

prof <- hm %>%
    filter(model == "adjusted") %>%
    select(gene, exposure, signed_logp) %>%
    pivot_wider(names_from = exposure, values_from = signed_logp) %>%
    column_to_rownames("gene") %>% as.matrix()
prof[is.na(prof)] <- 0
gene_order <- rownames(prof)[hclust(dist(prof), method = "average")$order]
hm <- hm %>% mutate(gene = factor(gene, levels = gene_order))

# Colour limits are symmetric around 0 and set from the data being plotted,
# so the adjusted-only heatmap gets a narrower scale than the side-by-side
# one (whose range is driven by the much stronger unadjusted associations).
build_heatmap <- function(hm_sub, filename, title, width) {
    lim <- max(abs(hm_sub$signed_logp), na.rm = TRUE)
    p <- ggplot(hm_sub, aes(x = exposure, y = gene, fill = signed_logp)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sig), size = 4.6, vjust = 0.78,
                  fontface = "bold", na.rm = TRUE) +
        scale_fill_gradientn(colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
                             na.value = "grey95", name = "sign(β) × -log10(p)") +
        scale_x_discrete(labels = heatmap_exposures) +
        facet_grid(~ panel) +
        labs(x = "", y = "", title = title,
             subtitle = "* p<0.05   ** p<0.01   *** p<0.001") +
        theme_Publication() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              panel.grid = element_blank(), legend.key.width = unit(1.2, "cm"))
    ggsave(file.path(out_dir, filename), p,
           width = width, height = 0.3 * length(gene_order) + 4, limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved: %s (colour limit ±%.1f)\n", filename, lim))
}

fig_width <- function(n_facet) 1.7 + n_facet * (0.42 * length(heatmap_exposures) + 1.2)

build_heatmap(hm, "heatmap_diet_saltgenes.pdf",
              "Baseline diet x osmoadaptation genes — HELIUS", width = fig_width(2))
build_heatmap(hm %>% filter(model == "adjusted"), "heatmap_diet_saltgenes_adjusted.pdf",
              "Baseline diet x osmoadaptation genes — HELIUS (fully adjusted)",
              width = fig_width(1))

# ── Heatmap: subgroups, Dutch vs SAS ───────────────────────────────────────────
hm_sub <- add_signed_logp(res_sub) %>%
    mutate(gene = factor(gene, levels = gene_order),
           panel = factor(subgroup, levels = eth_labels))
build_heatmap(hm_sub, "heatmap_diet_saltgenes_by_ethnicity.pdf",
              "Baseline diet x osmoadaptation genes — HELIUS, by ethnicity (adjusted: Age, Sex, PPI, BMI)",
              width = fig_width(2))

# ── Forest: gene load / richness per exposure ──────────────────────────────────
fp <- res %>%
    filter(outcome_type == "summary") %>%
    mutate(exposure = factor(exposure, levels = rev(names(exposures))),
           model = factor(model_labels[model], levels = rev(model_labels)),
           outcome = recode(outcome, gene_load = "Gene load (log10 RPKM)",
                            gene_richness = "Gene richness (count)"))

p_forest <- ggplot(fp, aes(x = estimate, y = exposure, colour = model)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, orientation = "y",
                  position = position_dodge(width = 0.6)) +
    geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
    scale_y_discrete(labels = exposures) +
    scale_colour_manual(values = c(`Fully adjusted` = "black", Unadjusted = "grey60"),
                        breaks = model_labels) +
    facet_wrap(~ outcome, scales = "free_x") +
    labs(x = "β per SD of diet exposure (95% CI)", y = "", colour = "",
         title = "Baseline diet vs osmoadaptation gene load / richness — HELIUS") +
    theme_Publication()
ggsave(file.path(out_dir, "forest_diet_saltgene_load_richness.pdf"), p_forest,
       width = 11, height = 6.5, device = cairo_pdf)

# ── Scatter: significant (p < 0.05) gene x diet pairs, fully adjusted model ────
make_scatter <- function(exposure, gene, pval) {
    d <- df %>% filter(!is.na(.data[[exposure]]))
    ggplot(d, aes(x = .data[[exposure]], y = .data[[paste0("log_", gene)]])) +
        geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.2, alpha = 0.6) +
        labs(title = gene, subtitle = sprintf("adjusted p = %s", fmt_p(pval)),
             x = exposures[[exposure]], y = "log10 gene abundance") +
        theme_Publication()
}

sig_pairs <- res %>% filter(model == "adjusted", outcome_type == "gene", pval < 0.05) %>% arrange(pval)
if (nrow(sig_pairs) > 0) {
    plist <- pmap(list(sig_pairs$exposure, sig_pairs$gene, sig_pairs$pval), make_scatter)
    nc <- min(3, length(plist))
    nr <- ceiling(length(plist) / nc)
    ggsave(file.path(out_dir, "scatter_significant_diet_gene_pairs.pdf"),
           ggarrange(plotlist = plist, labels = LETTERS[seq_along(plist)], nrow = nr, ncol = nc),
           width = nc * 4, height = nr * 4, limitsize = FALSE, device = cairo_pdf)
}

message(sprintf("\nDone. Results written to %s/", out_dir))
