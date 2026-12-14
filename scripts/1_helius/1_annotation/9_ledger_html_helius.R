# HELIUS salt-gene analysis — interactive gene x genus / species ledgers
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Refreshes the data embedded in the two interactive HTML heatmaps served via
# GitHub Pages:
#   docs/osmoadaptation_by_genus.html
#   docs/osmoadaptation_by_species.html
# Only the `const DATA = {...};` line in each page is replaced; layout, styling
# and JS stay as they are in docs/.
#
# Same summaries as scripts/1_helius/1_annotation/3_gene_by_genus_helius.R
# (Section 2, all genera) and 4_gene_by_species_helius.R, but with every
# classified species, not just the top 30. Rows open sorted by the log2 ratio
# below (highest first); Ward's D clustering on the per-gene-scaled profile and
# A-Z are the other orders. Gene columns come in two blocks by the NaCl
# model's direction (osmotolerant: direction_rho > 0, then osmosensitive),
# each by model rank. Families beyond the 50 most common are bucketed as "Other".
#
# Input: the refdb v11 unit-level annotation (annotate_unit_*.tsv), reported
# units only, on the same 12965 bins as the v9 run, so the bin table of
# script 1 still applies.
#
# NaCl summary columns: per row, the osmotolerant and osmosensitive sums and
# their log2 ratio, with the sets of scripts/nacl_scores.R (the public
# definition, omnipresent genes included). The NaCl model is per genome, so
# each bin's sum is its gene copies (raw_count) over the set, and a row's value
# is the mean over all its HQ bins, bins without any set gene counted as 0.
# The ratio is log2 of mean osmotolerant over mean osmosensitive, each mean
# plus half its smallest non-zero value across rows (the pseudocount rule of
# scripts/nacl_scores.R), so rows that lack one set get a finite, extreme
# ratio; the page marks those rows. The model's opu_permease feature, reported
# by the profile as opuAB, is the annotation's opu_permease unit.
#
# NaCl max column: the NaCl model's prediction per bin (highest % w/v NaCl a
# salt-out strain grows at, data/HELIUS/helius_bins_nacl_predictions.tsv), as
# the mean over the row's HQ bins, with the range across them. Bins the model
# flags as salt-in-like are out of its domain; the tooltip counts them.

library(tidyverse)
library(jsonlite)

out_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
max_family_colours <- 50

# scripts/detector_classes.R reads the v11 unit-level annotation.
source("scripts/detector_classes.R")
use_annotate_refdb("v11")
source("scripts/bin_quality.R")
# Families carried by most bins add no taxonomic contrast; see the header there
# for the cut and for the three families whose phenotype signal goes with them.
source("scripts/omnipresent_genes.R")
genes_excluded <- omnipresent_genes
source("scripts/profile_detectors.R")
source("scripts/nacl_scores.R")

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

bins_labelled <- bin_hq %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    mutate(
        genus_label = coalesce(genus, paste0("Unclassified (", phylum, ")")),
        species_label = case_when(
            !is.na(species) ~ species,
            !is.na(genus)   ~ paste0(genus, " sp."),
            TRUE            ~ paste0("Unclassified (", phylum, ")")
        )
    )

df_classified <- read_annotate_units("HELIUS", "copies_per_kb") %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded, value > 0) %>%
    inner_join(bins_labelled, by = "bin_id")

# ── NaCl summary per bin ─────────────────────────────────────────────────────
nacl_sets  <- report_nacl_sets(nacl_gene_sets(profile_reported_units()))
annot_unit <- c(opuAB = "opu_permease")
set_units  <- function(set) {
    g <- nacl_sets$gene[nacl_sets$main_set %in% set]
    coalesce(unname(annot_unit[g]), g)
}
up_units   <- set_units("nacl_up")
down_units <- set_units("nacl_down")

copies <- read_annotate_units("HELIUS", "raw_count")
missing <- setdiff(c(up_units, down_units), copies$gene)
if (length(missing)) stop("NaCl set units not reported by the annotation: ",
                          paste(missing, collapse = ", "))
bin_nacl <- copies %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "copies") %>%
    group_by(bin_id) %>%
    summarise(up   = sum(copies[gene %in% up_units]),
              down = sum(copies[gene %in% down_units]), .groups = "drop")
unannotated <- setdiff(bins_labelled$bin_id, bin_nacl$bin_id)
if (length(unannotated)) stop(length(unannotated), " HQ bins missing from the annotation")

bin_pred <- read_tsv("data/HELIUS/helius_bins_nacl_predictions.tsv", comment = "#",
                     show_col_types = FALSE) %>%
    transmute(bin_id = genome, pred = nacl_max_pred,
              salt_in = str_detect(flags, "salt_in_like"))
unpredicted <- setdiff(bins_labelled$bin_id, bin_pred$bin_id)
if (length(unpredicted)) stop(length(unpredicted), " HQ bins missing from the NaCl predictions")

# Gene columns: osmotolerant block, then osmosensitive, each by model rank.
# Annotation units carry the model's feature names (opu_permease included).
gene_blocks <- read_tsv(nacl_shap_path, show_col_types = FALSE) %>%
    filter(feature %in% unique(df_classified$gene)) %>%
    transmute(gene = feature, rank,
              block = if_else(direction_rho > 0, "osmotolerant", "osmosensitive")) %>%
    arrange(block != "osmotolerant", rank)
no_model <- setdiff(unique(df_classified$gene), gene_blocks$gene)
if (length(no_model)) stop("gene columns without a NaCl-model feature: ", paste(no_model, collapse = ", "))

# The page JS calls every row label "genus", so the JSON keys stay genus_*
# for both pages.
ledger_data <- function(label_col) {
    cells <- df_classified %>%
        rename(label = all_of(label_col)) %>%
        group_by(gene, label) %>%
        summarise(n = n(), v = mean(value), .groups = "drop") %>%
        group_by(gene) %>%
        mutate(s = scales::rescale(v, to = c(0, 1))) %>%
        ungroup() %>%
        arrange(gene, desc(n))

    clust_mat <- cells %>%
        select(gene, label, s) %>%
        pivot_wider(names_from = gene, values_from = s, values_fill = 0) %>%
        column_to_rownames("label") %>%
        as.matrix()
    row_order <- rownames(clust_mat)[hclust(dist(clust_mat), method = "ward.D")$order]

    family_raw <- df_classified %>%
        rename(label = all_of(label_col)) %>%
        count(label, family) %>%
        group_by(label) %>%
        slice_max(n, n = 1, with_ties = FALSE) %>%
        ungroup() %>%
        transmute(label, family = coalesce(family, "Unclassified"))

    top_families <- family_raw %>%
        count(family, sort = TRUE) %>%
        slice_head(n = max_family_colours) %>%
        pull(family)

    family <- family_raw %>%
        mutate(family = if_else(family %in% top_families, family, "Other")) %>%
        arrange(label)

    # Means over every HQ bin of the row; up and down rescaled to [0, 1]
    # across rows like a gene column, the ratio kept on its log2 scale.
    nacl <- bins_labelled %>%
        rename(label = all_of(label_col)) %>%
        filter(label %in% row_order) %>%
        inner_join(bin_nacl, by = "bin_id") %>%
        inner_join(bin_pred, by = "bin_id") %>%
        group_by(label) %>%
        summarise(bins = n(), up = mean(up), down = mean(down),
                  pred_min = min(pred), pred_max = max(pred), pred = mean(pred),
                  salt_in = sum(salt_in), .groups = "drop") %>%
        mutate(one_sided = up == 0 | down == 0,
               ratio  = log2((up + min(up[up > 0]) / 2) / (down + min(down[down > 0]) / 2)),
               s_up   = scales::rescale(up,   to = c(0, 1)),
               s_down = scales::rescale(down, to = c(0, 1)),
               s_pred = scales::rescale(pred, to = c(0, 1)))

    if (any(nacl$up == 0 & nacl$down == 0)) stop("a row has neither NaCl set")
    cat(sprintf("%s: %d rows, %d gene x row cells, %d genes; ratio range %.2f to %.2f, %d rows lack one set; NaCl max %.1f to %.1f%%, Spearman with ratio %.2f\n",
                label_col, length(row_order), nrow(cells), n_distinct(cells$gene),
                min(nacl$ratio), max(nacl$ratio), sum(nacl$one_sided),
                min(nacl$pred), max(nacl$pred),
                cor(nacl$pred, nacl$ratio, method = "spearman")))

    gene_list <- gene_blocks$gene[gene_blocks$gene %in% cells$gene]

    list(
        genes         = gene_list,
        gene_block    = as.list(setNames(gene_blocks$block[match(gene_list, gene_blocks$gene)],
                                         gene_list)),
        genus_order  = row_order,
        genus_family = as.list(setNames(family$family, family$label)),
        top_families = top_families,
        cells        = cells %>%
            transmute(gene, genus = label, n, v = round(v, 3), s = round(s, 4)),
        nacl_sets    = list(up = up_units, down = down_units),
        nacl         = nacl %>%
            transmute(genus = label, bins, up = round(up, 3), down = round(down, 3),
                      ratio = round(ratio, 3), one_sided, s_up = round(s_up, 4), s_down = round(s_down, 4),
                      pred = round(pred, 2), pred_min = round(pred_min, 2), pred_max = round(pred_max, 2),
                      salt_in, s_pred = round(s_pred, 4))
    )
}

inject_data <- function(html_path, data) {
    html <- read_lines(html_path)
    data_line <- grep("^const DATA = ", html)
    stopifnot(length(data_line) == 1)
    html[data_line] <- paste0("const DATA = ",
                              toJSON(data, dataframe = "rows", auto_unbox = TRUE,
                                     digits = NA, na = "null"),
                              ";")
    write_lines(html, html_path)
    cat("Updated:", html_path, "\n")
}

inject_data("docs/osmoadaptation_by_genus.html",   ledger_data("genus_label"))
inject_data("docs/osmoadaptation_by_species.html", ledger_data("species_label"))
