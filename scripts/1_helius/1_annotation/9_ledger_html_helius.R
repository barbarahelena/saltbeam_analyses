# HELIUS salt-gene analysis — interactive gene x genus / species ledgers
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Refreshes the data embedded in the two interactive HTML heatmaps served via
# GitHub Pages:
#   docs/gene_by_genus_ledger.html
#   docs/gene_by_species_ledger.html
# Only the `const DATA = {...};` line in each page is replaced; layout, styling
# and JS stay as they are in docs/.
#
# Same inputs and summaries as scripts/1_helius/1_annotation/3_gene_by_genus_helius.R
# (Section 2, all genera) and 4_gene_by_species_helius.R, but with every
# classified species, not just the top 30. Rows are ordered by Ward's D
# clustering on the per-gene-scaled profile; families beyond the 50 most
# common are bucketed as "Other".

library(tidyverse)
library(jsonlite)

out_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
max_family_colours <- 50

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built annotate_gene_counts.tsv (v9).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
source("scripts/bin_quality.R")
# Families carried by most bins add no taxonomic contrast; see the header there
# for the cut and for the three families whose phenotype signal goes with them.
source("scripts/omnipresent_genes.R")
genes_excluded <- omnipresent_genes

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_classified <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded, value > 0) %>%
    inner_join(bin_hq, by = "bin_id") %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    mutate(
        genus_label = coalesce(genus, paste0("Unclassified (", phylum, ")")),
        species_label = case_when(
            !is.na(species) ~ species,
            !is.na(genus)   ~ paste0(genus, " sp."),
            TRUE            ~ paste0("Unclassified (", phylum, ")")
        )
    )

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

    cat(sprintf("%s: %d rows, %d gene x row cells, %d genes\n",
                label_col, length(row_order), nrow(cells), n_distinct(cells$gene)))

    # Detector trust travels with the ledger: a carrier call for a family whose
    # cutoff sits inside its paralog score range is not the same claim as one for
    # a cleanly separated family, and the page says which is which.
    gene_list <- sort(unique(cells$gene))
    det       <- detector_table()
    gene_det  <- coalesce(det$detector_class[match(gene_list, det$family)],
                          "uncalibrated")

    list(
        genes         = gene_list,
        gene_detector = as.list(setNames(gene_det, gene_list)),
        genus_order  = row_order,
        genus_family = as.list(setNames(family$family, family$label)),
        top_families = top_families,
        cells        = cells %>%
            transmute(gene, genus = label, n, v = round(v, 3), s = round(s, 4))
    )
}

inject_data <- function(html_path, data) {
    html <- read_lines(html_path)
    data_line <- grep("^const DATA = ", html)
    stopifnot(length(data_line) == 1)
    html[data_line] <- paste0("const DATA = ",
                              toJSON(data, dataframe = "rows", auto_unbox = TRUE, digits = NA),
                              ";")
    write_lines(html, html_path)
    cat("Updated:", html_path, "\n")
}

inject_data("docs/gene_by_genus_ledger.html",   ledger_data("genus_label"))
inject_data("docs/gene_by_species_ledger.html", ledger_data("species_label"))
