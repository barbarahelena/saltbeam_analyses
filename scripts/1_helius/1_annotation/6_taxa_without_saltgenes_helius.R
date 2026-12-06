# HELIUS salt-gene analysis — taxa carrying none of the core salt genes
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins at the active quality tier (scripts/bin_quality.R, default HQ).
#
# galE and murB excluded from "core" — core housekeeping genes, not
# salt-specific — same convention as
# scripts/2_trials/4_annotation/4_saltgenes_assembly.R Section 4.

library(tidyverse)

out_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built annotate_gene_counts.tsv (v9).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
source("scripts/bin_quality.R")
source("scripts/omnipresent_genes.R")
# This script asks which taxa carry NONE of the core genes, so it is an absence
# claim: a family whose cutoff sits above some of its own true positives can
# manufacture a false "without". Only absence-safe families may contribute.
#
# The omnipresent families go too, which makes this a strictly harder test: the
# families most bins carry are the ones that kept a taxon off the "without"
# list, so dropping them can only lengthen it. Read the result as "carries none
# of the discriminating genes", not "carries no salt gene at all".
#
# ONE GENE DOES ALL OF IT. The absence-safe gate already removed every
# omnipresent family except ktrA, so ktrA alone is the difference between the
# two versions of this result: genera without a core gene go 88/333 to 191/333
# and species 219/720 to 413/720. ktrA sits at 0.53 bin prevalence in 190
# genera and is absence_safe only as an upper bound (paralogs inflate it), so
# neither count is the more honest one on its own — the pair brackets how much
# of the "without" claim rests on a single paralog-prone detector.
genes_excluded <- union(genes_unusable_for("absence"), omnipresent_genes)

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq, by = "bin_id")

gene_cols  <- unique(df_long$gene)
core_genes <- setdiff(gene_cols, c("galE", "murB"))

bin_core <- df_long %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    group_by(bin_id, genus, phylum, species) %>%
    summarise(any_core_gene = any(present[gene %in% core_genes]), .groups = "drop")

genus_summary <- bin_core %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    group_by(genus) %>%
    summarise(n_assemblies = n(), any_core_gene = any(any_core_gene), .groups = "drop")

genus_absent <- genus_summary %>% filter(!any_core_gene) %>% select(-any_core_gene) %>% arrange(genus)

species_summary <- bin_core %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    group_by(species_label) %>%
    summarise(n_assemblies = n(), any_core_gene = any(any_core_gene), .groups = "drop")

species_absent <- species_summary %>% filter(!any_core_gene) %>% select(-any_core_gene) %>% arrange(species_label)

write.csv2(genus_absent, file.path(out_dir, "genera_without_salt_genes.csv"), row.names = FALSE)
write.csv2(species_absent, file.path(out_dir, "species_without_salt_genes.csv"), row.names = FALSE)

cat(sprintf("Taxa carrying none of the core salt genes (galE + murB excluded, %d genes checked):\n", length(core_genes)))
cat(sprintf("  Genera:  %d / %d have no core salt gene in any of their assemblies\n",
            nrow(genus_absent), nrow(genus_summary)))
cat(sprintf("  Species: %d / %d have no core salt gene in any of their assemblies\n",
            nrow(species_absent), nrow(species_summary)))
cat("Saved: genera_without_salt_genes.csv, species_without_salt_genes.csv\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/8_gene_taxonomic_breadth_helius.R.")
