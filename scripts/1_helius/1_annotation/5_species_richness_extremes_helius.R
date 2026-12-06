# HELIUS salt-gene analysis — species with the highest and lowest gene richness
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy/depth, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel.
#
# "Total gene count" = breadth, not abundance: the number of distinct panel
# genes (of the 37 after exclusions) a species carries in >=1 of its own
# bins. This is the one script in 2_annotation/ that applies the depth
# filter (bin_depth_total, from bin_depths_summary_*.tsv) on top of the
# usual MIMAG quality filter — a low-depth bin's "gene absent" calls are
# unreliable (could be a coverage/assembly artifact, not a real biological
# absence), and that unreliability matters more here than elsewhere because
# the whole point of this script is to find the species at the very bottom
# of the richness distribution.
#
# min_bin_depth was originally set to 1x (a no-op safety net, since every
# bin in the current bin_depths_summary_*.tsv batches clears >=1x summed
# depth) then raised — 10x, 20x, 30x — because low-coverage bins were
# suspected of skewing the low end of the richness ranking: a "gene
# absent" call in a thin bin is more likely a coverage artifact than real
# biological absence, and that risk is concentrated exactly where this
# script looks. Brought back down to 10x: 30x was discarding 59% of MIMAG
# bins, which trades the coverage-artifact problem for a shrinking,
# potentially biased sample (species need >=3 surviving bins to be
# ranked at all) for a low end that had barely moved (2-4 vs 2-3 genes).
min_bin_depth <- 10

# Species need >=3 bins to be ranked (same floor as min_n_test in
# scripts/2_trials/4_annotation/4a_linda_species_assembly.R): without it, "lowest"
# richness is dominated by singleton-bin species that may simply have too
# little assembled genome to detect genes in, not a real biological absence.
min_bins_richness <- 3

# Number of species shown at each end of the richness distribution.
n_extreme <- 30

library(tidyverse)
library(ggthemes)
library(ggsci)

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
# Families carried by most bins add no taxonomic contrast; see the header there
# for the cut and for the three families whose phenotype signal goes with them.
source("scripts/omnipresent_genes.R")
genes_excluded <- omnipresent_genes

bin_annotation <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE)

# ── Depth filter, scoped to THIS script only ───────────────────────────────────
bin_hq_depth <- bin_annotation %>%
    filter_bin_quality() %>%
    filter(coalesce(bin_depth_total, 0) >= min_bin_depth)

n_mimag <- sum(as.logical(as.character(
    bin_annotation[[bin_quality_flag()]])), na.rm = TRUE)
n_depth_excluded <- n_mimag - nrow(bin_hq_depth)
cat(sprintf("bins at the active quality tier: %d\n", n_mimag))
cat(sprintf("Additionally excluded by depth filter (>=%.0fx summed depth): %d\n", min_bin_depth, n_depth_excluded))
cat(sprintf("Bins used for richness scoring: %d\n", nrow(bin_hq_depth)))

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq_depth, by = "bin_id")

gene_cols <- unique(df_long$gene)

df_classified <- df_long %>% filter(present, !is.na(genus) | !is.na(phylum))

# ══════════════════════════════════════════════════════════════════════════════
# SPECIES WITH THE HIGHEST AND LOWEST GENE RICHNESS (TOP n_extreme EACH)
# ══════════════════════════════════════════════════════════════════════════════
# Built from df_long (not df_classified, which is already filtered to
# present==TRUE) so species carrying ZERO panel genes are still counted at
# 0 and can appear on the "lowest" end — they're otherwise invisible to a
# table that only lists present carriers.

species_bin_counts <- df_long %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    distinct(bin_id, species_label) %>%
    count(species_label, name = "n_bins")

species_richness <- df_long %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    group_by(species_label, gene) %>%
    summarise(any_present = any(present), .groups = "drop") %>%
    group_by(species_label) %>%
    summarise(n_genes = sum(any_present), .groups = "drop") %>%
    left_join(species_bin_counts, by = "species_label") %>%
    filter(n_bins >= min_bins_richness)

taxon_lookup <- df_long %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    distinct(species_label, genus, phylum)

species_richness <- species_richness %>%
    left_join(taxon_lookup, by = "species_label") %>%
    mutate(genus_group = coalesce(genus, paste0("Unclassified: ", phylum)))

# Drop placeholder genera: GTDB gives uncultured/MAG-only lineages
# alphanumeric codes (CAG-269, UBA11524, F23-B02, Zag111, RUG131, ...)
# referencing the assembly project that first delineated them, and not
# a Latin binomial — not a species anyone can currently grow. Every such
# code contains a digit; validly/informally named genera never do, even
# their _A/_B/_C polyphyletic-split variants (checked across all 481
# genera in bin_annotation_merged.csv: digit-presence cleanly separates
# the two groups with no false positives). Excluding on that basis is
# more complete than a CAG-only filter, since the same "unculturable"
# problem applies equally to every other placeholder prefix.
n_before_placeholder_filter <- nrow(species_richness)
species_richness <- species_richness %>% filter(!str_detect(genus_group, "[0-9]"))
cat(sprintf("Excluded %d species in GTDB placeholder (uncultured) genera from richness ranking\n",
            n_before_placeholder_filter - nrow(species_richness)))

extreme_species <- bind_rows(
    species_richness %>% slice_max(n_genes, n = n_extreme, with_ties = FALSE) %>% mutate(group = "Highest"),
    species_richness %>% slice_min(n_genes, n = n_extreme, with_ties = FALSE) %>% mutate(group = "Lowest")
) %>%
    mutate(group = factor(group, levels = c("Highest", "Lowest")))

write.csv2(extreme_species, file.path(out_dir, "species_richness_extremes.csv"), row.names = FALSE)
cat(sprintf("\nSaved species_richness_extremes.csv — %d species with >=%d bins scored; highest range %d-%d genes (of %d), lowest range %d-%d genes\n",
            nrow(species_richness), min_bins_richness,
            min(extreme_species$n_genes[extreme_species$group == "Highest"]),
            max(extreme_species$n_genes[extreme_species$group == "Highest"]),
            length(gene_cols),
            min(extreme_species$n_genes[extreme_species$group == "Lowest"]),
            max(extreme_species$n_genes[extreme_species$group == "Lowest"])))

species_order_extreme <- extreme_species %>%
    arrange(group, desc(n_genes)) %>%
    pull(species_label)

species_gene_grid <- expand_grid(gene = gene_cols, species_label = extreme_species$species_label)

p_extremes <- df_classified %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    filter(species_label %in% extreme_species$species_label) %>%
    group_by(gene, species_label) %>%
    summarise(mean_value = mean(value), .groups = "drop") %>%
    right_join(species_gene_grid, by = c("gene", "species_label")) %>%
    left_join(extreme_species %>% select(species_label, group), by = "species_label") %>%
    mutate(species_label = factor(species_label, levels = rev(species_order_extreme)),
           gene = factor(gene, levels = gene_cols)) %>%
    ggplot(aes(x = gene, y = species_label, fill = mean_value)) +
    geom_tile(colour = "white") +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene coverage",
                         trans = "log10", labels = scales::label_number(big.mark = ","), na.value = "white") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "",
         title = "Species with the highest and lowest osmoadaptation gene richness",
         subtitle = sprintf("Top/bottom %d by distinct genes carried (of %d), species with >=%d depth-filtered bins",
                             n_extreme, length(gene_cols), min_bins_richness)) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 10, face = "italic"),
          panel.grid = element_blank(), strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "species_richness_extremes.pdf"), p_extremes,
       width = 12, height = 11 * (2 * n_extreme) / 40, device = cairo_pdf)
cat("Saved: species_richness_extremes.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SAME RANKING, ONE SPECIES PER GENUS (dedupes strain-level splits like the
# Prevotella copri complex and repeated CAG- placeholder genera, which
# otherwise crowd the plain species-level list and limit its interpretability)
# ══════════════════════════════════════════════════════════════════════════════
# Per genus_group, keep only its single most extreme species in each
# direction, then take the top/bottom n_extreme genera from that deduped set.

extreme_species_genus <- bind_rows(
    species_richness %>% arrange(desc(n_genes)) %>% distinct(genus_group, .keep_all = TRUE) %>%
        slice_max(n_genes, n = n_extreme, with_ties = FALSE) %>% mutate(group = "Highest"),
    species_richness %>% arrange(n_genes) %>% distinct(genus_group, .keep_all = TRUE) %>%
        slice_min(n_genes, n = n_extreme, with_ties = FALSE) %>% mutate(group = "Lowest")
) %>%
    mutate(group = factor(group, levels = c("Highest", "Lowest")))

write.csv2(extreme_species_genus, file.path(out_dir, "species_richness_extremes_by_genus.csv"), row.names = FALSE)
cat(sprintf("Saved species_richness_extremes_by_genus.csv — %d genera represented; highest range %d-%d genes (of %d), lowest range %d-%d genes\n",
            n_distinct(species_richness$genus_group),
            min(extreme_species_genus$n_genes[extreme_species_genus$group == "Highest"]),
            max(extreme_species_genus$n_genes[extreme_species_genus$group == "Highest"]),
            length(gene_cols),
            min(extreme_species_genus$n_genes[extreme_species_genus$group == "Lowest"]),
            max(extreme_species_genus$n_genes[extreme_species_genus$group == "Lowest"])))

species_order_extreme_genus <- extreme_species_genus %>%
    arrange(group, desc(n_genes)) %>%
    pull(species_label)

species_gene_grid_genus <- expand_grid(gene = gene_cols, species_label = extreme_species_genus$species_label)

p_extremes_genus <- df_classified %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    filter(species_label %in% extreme_species_genus$species_label) %>%
    group_by(gene, species_label) %>%
    summarise(mean_value = mean(value), .groups = "drop") %>%
    right_join(species_gene_grid_genus, by = c("gene", "species_label")) %>%
    left_join(extreme_species_genus %>% select(species_label, group), by = "species_label") %>%
    mutate(species_label = factor(species_label, levels = rev(species_order_extreme_genus)),
           gene = factor(gene, levels = gene_cols)) %>%
    ggplot(aes(x = gene, y = species_label, fill = mean_value)) +
    geom_tile(colour = "white") +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene coverage",
                         trans = "log10", labels = scales::label_number(big.mark = ","), na.value = "white") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "",
         title = "Species with the highest and lowest osmoadaptation gene richness, one per genus",
         subtitle = sprintf("Top/bottom %d genera (most extreme species each) by distinct genes carried (of %d), species with >=%d depth-filtered bins",
                             n_extreme, length(gene_cols), min_bins_richness)) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 10, face = "italic"),
          panel.grid = element_blank(), strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "species_richness_extremes_by_genus.pdf"), p_extremes_genus,
       width = 12, height = 11 * (2 * n_extreme) / 40, device = cairo_pdf)
cat("Saved: species_richness_extremes_by_genus.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/6_taxa_without_saltgenes_helius.R.")
