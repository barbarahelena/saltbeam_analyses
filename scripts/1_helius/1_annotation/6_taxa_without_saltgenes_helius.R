# HELIUS salt-gene analysis — taxa carrying none of the core salt genes
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins only (mimag_hq).
#
# galE and murB excluded from "core" — core housekeeping genes, not
# salt-specific — same convention as
# scripts/2_trials/4_annotation/4_saltgenes_assembly.R Section 4.

library(tidyverse)

out_dir <- "results/1_helius/saltgenes_assembly_helius"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Genes whose v8 HMM cutoff has F1 < 0.6 (data/refdb_v8_method_summary.tsv, method = hmm)
# are annotated too unreliably to interpret and are dropped from the panel.
# Same rule as scripts/2_trials/4_annotation/4_saltgenes_assembly.R.
min_hmm_f1 <- 0.6
genes_excluded <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "hmm", f1 < min_hmm_f1) %>%
    pull(family)

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter(mimag_hq)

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
message("Continue with scripts/1_helius/1_annotation/7_saltgenes_systems_helius.R.")
