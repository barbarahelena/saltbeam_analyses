# Osmotolerant / osmosensitive gene sums and their ratio — shared definition
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The same scores as the public-metagenome analysis
# (../publicdata_analyses/scripts/03_analysis/osmo_covariates.R), so HELIUS,
# SALT-3 and BEAM can be read against those results.
#
# SETS come from the refdb v11 NaCl model: a per-genome model predicting a
# strain's maximum NaCl tolerance from its gene copies. Its SHAP importance
# table (data/refdb_v11_nacl_shap_importance.tsv, copied from
# methodspaper_figures/data/v11/nacl_model/explain/) ranks the features; among
# the top TOP_N, a gene whose copies push the prediction up (direction_rho > 0)
# is osmotolerant and one that pushes it down is osmosensitive. Features that
# are not genes (total_proteins, gc, n_contigs) and genes the profile does not
# report drop out. The model's opu_permease feature is reported as opuAB.
#
# On the v11 profile run, with TOP_N = 30, this gives
#   nacl_up    osmotolerant   betL, opuAB, trkA, ectA, ktrA, mrpE, mrpB, ectC, betA,
#                             ectB, mrpF, otsB, mrpG, teaA, gor
#   nacl_down  osmosensitive  kdpA, nhaA, mscL, gshB, otsA
# The osmosensitive set is then every reported osmosensitive gene, so there is
# no all-genes osmosensitive sum.
#
# SCORES, each summed RPM over its set, per sample:
#   osmo_sum        all reported genes
#   nacl_up         osmotolerant set
#   nacl_down       osmosensitive set
#   nacl_ratio      log2(nacl_up / nacl_down)
#   nacl_up_all     every reported osmotolerant gene (adds gshA, gshF)
# Sodium sensitivity scores (nacl_sodium_sens_cols), used where the exposure is
# salt, as in the public osmo_sodium.R:
#   nacl_ratio_all    log2(nacl_up_all / nacl_down)
#   nacl_up_top10     the 10 highest-ranked reported osmotolerant genes
#   nacl_ratio_top10  log2(nacl_up_top10 / nacl_down)
# The model is per genome, so a sum over a set measures how much of the
# community's gene content is of the osmotolerant or osmosensitive kind.
#
# The sets ignore scripts/omnipresent_genes.R on purpose: trkA and ktrA are in
# the osmotolerant set because the public analysis has them, and a score that
# differed between the two projects could not be compared.
#
# Summing RPM across families mixes detectors with different recall
# (scripts/profile_detectors.R), so a score's absolute level is not a gene
# count; across samples, within one cohort, it ranks communities.

library(tidyverse)

nacl_shap_path <- "data/refdb_v11_nacl_shap_importance.tsv"
nacl_top_n     <- 30
nacl_up_top    <- 10
nacl_feature_unit <- c(opu_permease = "opuAB")

nacl_score_cols <- c("nacl_ratio", "nacl_up", "nacl_down", "osmo_sum", "nacl_up_all")
nacl_sodium_sens_cols <- c("nacl_ratio_all", "nacl_up_top10", "nacl_ratio_top10")
nacl_score_labels <- c(
    nacl_ratio       = "Osmotolerant / osmosensitive (log2)",
    nacl_up          = "Osmotolerant genes",
    nacl_down        = "Osmosensitive genes",
    osmo_sum         = "All osmoadaptation genes",
    nacl_up_all      = "Osmotolerant, all genes (sens.)",
    nacl_ratio_all   = "All osmotolerant / osmosensitive (log2, sens.)",
    nacl_up_top10    = "Osmotolerant, top 10 (sens.)",
    nacl_ratio_top10 = "Top-10 osmotolerant / osmosensitive (log2, sens.)"
)

# One row per reported gene: its model rank, direction and set. Errors if a
# reported gene has no model feature, as the public script does.
nacl_gene_sets <- function(genes, shap_path = nacl_shap_path, top_n = nacl_top_n) {
    shap <- read_tsv(shap_path, show_col_types = FALSE) %>%
        mutate(unit = coalesce(unname(nacl_feature_unit[feature]), feature),
               top  = rank <= top_n)
    unmatched <- setdiff(genes, shap$unit)
    if (length(unmatched)) {
        stop("reported genes missing from the NaCl model: ", paste(unmatched, collapse = ", "))
    }
    shap %>%
        filter(unit %in% genes) %>%
        transmute(gene = unit, model_feature = feature, group, rank, mean_abs_shap,
                  direction_rho, top,
                  direction = if_else(direction_rho > 0, "osmotolerant", "osmosensitive"),
                  main_set  = case_when(top & direction_rho > 0 ~ "nacl_up",
                                        top & direction_rho < 0 ~ "nacl_down",
                                        .default = NA_character_)) %>%
        arrange(rank)
}

# Adds the scores and the sodium sensitivity scores (raw RPM sums; ratios on
# log2) to a wide table with one column per gene. `genes` are the gene columns.
add_nacl_scores <- function(wide, genes, sets = nacl_gene_sets(genes)) {
    up       <- sets$gene[sets$main_set %in% "nacl_up"]
    down     <- sets$gene[sets$main_set %in% "nacl_down"]
    up_all   <- sets$gene[sets$direction_rho > 0]
    up_top10 <- nacl_up_top10_genes(sets)
    out <- wide %>%
        mutate(osmo_sum         = rowSums(across(all_of(genes))),
               nacl_up          = rowSums(across(all_of(up))),
               nacl_down        = rowSums(across(all_of(down))),
               nacl_ratio       = log2(nacl_up / nacl_down),
               nacl_up_all      = rowSums(across(all_of(up_all))),
               nacl_ratio_all   = log2(nacl_up_all / nacl_down),
               nacl_up_top10    = rowSums(across(all_of(up_top10))),
               nacl_ratio_top10 = log2(nacl_up_top10 / nacl_down))
    ratios <- c("nacl_ratio", "nacl_ratio_all", "nacl_ratio_top10")
    bad <- sum(!is.finite(as.matrix(out[ratios])))
    if (bad > 0) stop(sprintf("%d ratio value(s) not finite: a set sums to zero", bad))
    out
}

# The highest-ranked reported osmotolerant genes, whatever TOP_N.
nacl_up_top10_genes <- function(sets) {
    sets %>% filter(direction_rho > 0) %>% arrange(rank) %>%
        head(nacl_up_top) %>% pull(gene)
}

# Score on the analysis scale: log10 with half the smallest non-zero value as
# pseudocount (the public script's logt), the ratios as they are.
nacl_log <- function(x, score) {
    if (grepl("^nacl_ratio", score)) return(x)
    log10(x + min(x[x > 0], na.rm = TRUE) / 2)
}

# Replaces every score column present with its analysis-scale version.
nacl_to_log <- function(df) {
    for (s in intersect(c(nacl_score_cols, nacl_sodium_sens_cols), names(df))) {
        df[[s]] <- nacl_log(df[[s]], s)
    }
    df
}

# Printed once per script, so a log says which genes each score sums.
report_nacl_sets <- function(sets) {
    cat(sprintf(paste0("NaCl sets (v11 model, top %d features):\n  osmotolerant  %s\n",
                       "  osmosensitive %s\n  top-10 osmotolerant (sens.) %s\n"),
                nacl_top_n,
                paste(sets$gene[sets$main_set %in% "nacl_up"], collapse = ", "),
                paste(sets$gene[sets$main_set %in% "nacl_down"], collapse = ", "),
                paste(nacl_up_top10_genes(sets), collapse = ", ")))
    invisible(sets)
}
