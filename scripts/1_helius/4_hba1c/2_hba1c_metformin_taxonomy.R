# HELIUS — is the HbA1c signal metformin, Enterobacteriaceae, or the diabetic tail
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Script 1 shows the association attenuating when metformin and taxonomy enter
# the model. Adjustment alone cannot say which of the two did the work, because
# metformin expands Enterobacteriaceae and Enterobacteriaceae carry most of the
# panel, so the two covariates compete for the same variance. This script
# separates them by removing the people instead of adjusting for them, and by
# putting the gene and the taxon in one model.
#
# Section 1: Does metformin move the microbiome in this cohort
# Section 2: Exclusion — metformin users, all glucose-lowering drugs, diabetes
# Section 3: Stratified — the association inside the non-diabetic range
# Section 4: Taxonomic axis as the exposure instead of a gene
# Section 5: Index gene against Enterobacteriaceae, alone and together
# Section 6: Which genera carry the HbA1c-associated genes
#
# WHY THE NON-DIABETIC STRATUM IS THE DECIDING TEST
# HbA1c in this cohort runs from the normal range to 123 mmol/mol. A handful of
# people with poorly controlled diabetes can carry an association on their own,
# and those are the same people who take metformin and who have the most
# disturbed microbiome. An association that holds across the normal range is a
# statement about glycaemia; one that appears only when the diabetic tail is
# included is a statement about diabetes and its treatment.

library(tidyverse)
library(ggsci)

source("scripts/1_helius/4_hba1c/hba1c_cohort.R")

out_dir <- "results/1_helius/4_hba1c/hba1c_metformin_taxonomy"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df <- hba1c_cohort()
per_visit <- map(set_names(visits), ~ hba1c_visit(df, .x))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: DOES METFORMIN MOVE THE MICROBIOME HERE
# ══════════════════════════════════════════════════════════════════════════════

met_tax <- map_dfr(visits, function(v) {
    d <- per_visit[[v]]
    map_dfr(c("log_ent", "log_pse", "richness", "shannon"), function(tv) {
        dd <- d %>% select(y = all_of(tv), Metformin, all_of(base_covars)) %>% drop_na()
        fit <- lm(reformulate(c("Metformin", base_covars), "y"), data = dd)
        ct  <- summary(fit)$coefficients
        rn  <- grep("^Metformin", rownames(ct), value = TRUE)[1]
        tibble(visit = v, measure = tv, n = nrow(dd),
               n_users = sum(dd$Metformin == "Yes"),
               estimate = ct[rn, 1], se = ct[rn, 2], pval = ct[rn, 4])
    })
})
write.csv2(met_tax, file.path(out_dir, "metformin_vs_microbiome.csv"), row.names = FALSE)
cat("\n=== Metformin use vs the taxonomic measures (age/sex adjusted) ===\n")
print(as.data.frame(met_tax), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: EXCLUSION INSTEAD OF ADJUSTMENT
# ══════════════════════════════════════════════════════════════════════════════
# Each subsample drops a group rather than conditioning on it, so the estimate
# is not standing on a handful of people in one covariate cell.

subsamples <- list(
    `all participants`     = function(d) d,
    `metformin excluded`   = function(d) d %>% filter(Metformin != "Yes"),
    `all gluc. drugs excl` = function(d) d %>% filter(GlucLowDrugs != "Yes"),
    `diabetes excluded`    = function(d) d %>% filter(DM != "Yes")
)
sub_covars <- c(base_covars, "BMI")

sub_res <- map_dfr(visits, function(v) {
    d0 <- per_visit[[v]]
    map_dfr(names(subsamples), function(lab) {
        d <- subsamples[[lab]](d0)
        out <- map_dfr(attr(d0, "genes"), ~ fit_rung(d, .x, sub_covars))
        if (!nrow(out)) return(NULL)
        out %>% mutate(visit = v, subsample = lab)
    })
}) %>%
    group_by(visit, subsample) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(subsample = factor(subsample, levels = names(subsamples)))

write.csv2(sub_res %>% arrange(visit, subsample, pval),
           file.path(out_dir, "exclusion_analyses_all_genes.csv"), row.names = FALSE)

sub_summ <- sub_res %>% group_by(visit, subsample) %>%
    summarise(n = first(n), n_genes = n(), positive = sum(estimate > 0),
              nominal = sum(pval < 0.05), q05 = sum(qval < 0.05),
              min_p = signif(min(pval), 3), .groups = "drop")
write.csv2(sub_summ, file.path(out_dir, "exclusion_summary.csv"), row.names = FALSE)
cat("\n=== Gene vs HbA1c (age/sex/BMI) in each subsample ===\n")
print(as.data.frame(sub_summ), row.names = FALSE)

cat("\n=== Genes at q<0.05 in any subsample ===\n")
hits <- sub_res %>% filter(qval < 0.05) %>% arrange(visit, subsample, pval)
if (nrow(hits)) {
    print(as.data.frame(hits %>% select(visit, subsample, gene, n, estimate, se, pval, qval)),
          row.names = FALSE, digits = 3)
} else {
    cat("none\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: THE NON-DIABETIC RANGE
# ══════════════════════════════════════════════════════════════════════════════
# Two ways of restricting to the normal range: by diagnosis, and by HbA1c
# itself at the diagnostic threshold of 48 mmol/mol, which does not depend on
# whether the diabetes was recorded.

strata <- list(
    `HbA1c < 48 mmol/mol` = function(d) d %>% filter(HbA1c < 48),
    `HbA1c < 42 mmol/mol` = function(d) d %>% filter(HbA1c < 42)
)
strat_res <- map_dfr(visits, function(v) {
    d0 <- per_visit[[v]]
    map_dfr(names(strata), function(lab) {
        d <- strata[[lab]](d0)
        out <- map_dfr(attr(d0, "genes"), ~ fit_rung(d, .x, sub_covars))
        if (!nrow(out)) return(NULL)
        out %>% mutate(visit = v, stratum = lab)
    })
}) %>%
    group_by(visit, stratum) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup()

write.csv2(strat_res %>% arrange(visit, stratum, pval),
           file.path(out_dir, "normal_range_strata.csv"), row.names = FALSE)
cat("\n=== Restricted to the sub-diagnostic HbA1c range ===\n")
print(as.data.frame(strat_res %>% group_by(visit, stratum) %>%
    summarise(n = first(n), n_genes = n(), positive = sum(estimate > 0),
              nominal = sum(pval < 0.05), q05 = sum(qval < 0.05),
              min_p = signif(min(pval), 3), .groups = "drop")), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: TAXONOMIC AXIS AS THE EXPOSURE
# ══════════════════════════════════════════════════════════════════════════════
# Swap the gene for a taxonomic summary and refit. A taxonomic measure that
# predicts HbA1c as well as the genes do is the competing explanation, since
# the genes are measured as a share of the same reads.

tax_res <- map_dfr(visits, function(v) {
    d <- per_visit[[v]]
    map_dfr(c("log_ent", "log_pse", "richness", "shannon"), function(tv) {
        map_dfr(list(`age/sex` = base_covars, `+ BMI` = c(base_covars, "BMI"),
                     `+ metformin` = c(base_covars, "BMI", "Metformin")),
                function(cv) {
                    dd <- d %>% select(y = HbA1c, x = all_of(tv), any_of(cv)) %>% drop_na()
                    fit <- lm(reformulate(c("x", intersect(cv, names(dd))), "y"), data = dd)
                    ct  <- summary(fit)$coefficients["x", ]
                    tibble(n = nrow(dd), estimate = ct[[1]], se = ct[[2]], pval = ct[[4]])
                }, .id = "model") %>%
            mutate(visit = v, measure = tv)
    })
})
write.csv2(tax_res, file.path(out_dir, "taxonomic_axis_vs_hba1c.csv"), row.names = FALSE)
cat("\n=== Taxonomic measure as the exposure instead of a gene ===\n")
print(as.data.frame(tax_res %>% select(visit, measure, model, n, estimate, se, pval)),
      row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: INDEX GENE AGAINST THE ENTEROBACTERIACEAE AXIS
# ══════════════════════════════════════════════════════════════════════════════
# The index gene is read from script 1's ladder, not named here: the panel moves
# with the refdb, and a hardcoded gene would quietly test whichever family
# happened to lead under an older version.

ladder_path <- "results/1_helius/4_hba1c/hba1c_adjustment_ladder/adjustment_ladder_all_genes.csv"
if (!file.exists(ladder_path)) {
    stop("Run scripts/1_helius/4_hba1c/1_hba1c_adjustment_ladder.R first — the index gene comes from its output")
}
lad <- read.csv2(ladder_path, stringsAsFactors = FALSE) %>%
    mutate(pval = as.numeric(pval))
index_gene <- lad %>% filter(model == "+ BMI") %>%
    slice_min(pval, n = 1, with_ties = FALSE) %>% pull(gene)
cat(sprintf("\nIndex gene (strongest at the + BMI rung): %s\n", index_gene))

h2h <- map_dfr(visits, function(v) {
    d <- per_visit[[v]] %>%
        select(y = HbA1c, x = all_of(paste0("log_", index_gene)),
               log_ent, all_of(base_covars), BMI) %>% drop_na()
    grab <- function(rhs, term, label) {
        fit <- lm(as.formula(paste("y ~", rhs)), data = d)
        ct  <- summary(fit)$coefficients
        if (!term %in% rownames(ct)) return(NULL)
        est <- ct[term, 1]; sse <- ct[term, 2]; pv <- ct[term, 4]
        tibble(visit = v, term = if (term == "x") index_gene else "Enterobacteriaceae",
               model = label, n = nrow(d), estimate = est, se = sse, pval = pv)
    }
    cov0 <- paste(c(base_covars, "BMI"), collapse = " + ")
    bind_rows(
        grab(paste("x", cov0, sep = " + "), "x", "alone"),
        grab(paste("log_ent", cov0, sep = " + "), "log_ent", "alone"),
        grab(paste("x + log_ent", cov0, sep = " + "), "x", "both"),
        grab(paste("x + log_ent", cov0, sep = " + "), "log_ent", "both")
    ) %>% mutate(r_gene_ent = cor(d$x, d$log_ent))
})
write.csv2(h2h, file.path(out_dir, "index_gene_vs_enterobacteriaceae.csv"), row.names = FALSE)
cat(sprintf("\n=== %s against the Enterobacteriaceae axis ===\n", index_gene))
print(as.data.frame(h2h %>% arrange(visit, term, model)), row.names = FALSE, digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6: WHICH GENERA CARRY THE HbA1c-ASSOCIATED GENES
# ══════════════════════════════════════════════════════════════════════════════
# If the associated genes sit in the same few genera, the gene-level results are
# a taxonomic result wearing gene labels.

hba1c_genes <- lad %>% filter(model == "+ BMI", pval < 0.05) %>%
    pull(gene) %>% unique()
cat(sprintf("\nGenes nominal at the + BMI rung: %s\n",
            if (length(hba1c_genes)) paste(hba1c_genes, collapse = ", ") else "none"))

cg <- read.csv2("results/1_helius/1_annotation/saltgenes_assembly_helius/saltgene_carriers_genus.csv",
                stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier), ~ as.logical(as.character(.))))

if (length(hba1c_genes)) {
    car <- cg %>% filter(classifiable, carrier, gene %in% hba1c_genes)
    if (nrow(car)) {
        ov <- car %>% count(taxon, name = "n_genes_carried") %>%
            arrange(desc(n_genes_carried))
        write.csv2(ov, file.path(out_dir, "carrier_genera_of_hba1c_genes.csv"),
                   row.names = FALSE)
        cat("\n=== Genera carrying the most of them ===\n")
        print(as.data.frame(head(ov, 15)), row.names = FALSE)
        cat(sprintf("\nEnterobacteriaceae genera among the carriers: %s\n",
                    paste(sort(unique(cg$taxon[cg$taxon %in% ov$taxon &
                        cg$family == "Enterobacteriaceae"])), collapse = ", ")))
    } else {
        cat("\nNo catalogue entries for those genes\n")
    }
}

cat(sprintf("\nDone. Written to %s/\n", out_dir))
