# HELIUS salt-gene analysis — taxonomic breadth per gene
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins at the active quality tier (scripts/bin_quality.R, default HQ), same filter as scripts 2-4/6-7.
#
# This is the gene-centric complement to
# scripts/1_helius/1_annotation/5_species_richness_extremes_helius.R (which
# asks, per TAXON, how many genes it carries). Here the question runs the
# other way: per GENE, how many distinct taxa carry it, at each rank
# (phylum/family/genus/species) — is a gene a housekeeping-like feature
# found across the whole community, or restricted to a narrow clade?
#
# Raw taxon counts alone conflate two different things: a gene present in 5
# phyla could be genuinely spread across the community, or 99% carried by
# one dominant phylum with a handful of stray hits elsewhere. Section 2 adds
# phylum-level Pielou evenness (Shannon H / log(n_phyla), on carrier-bin
# counts per phylum) to separate "how many phyla" from "how evenly spread
# across them" — the same vegan::diversity() Shannon machinery used for
# sample diversity in scripts/2_trials/1_per_study/beam/6_ordination_beam.R, applied here
# to genes-across-taxa instead of samples-across-taxa.
#
# GTDB placeholder genera/species (uncultured MAG-only lineages, e.g.
# CAG-269, UBA11524 — see script 5's header) are NOT excluded here, unlike
# script 5: a placeholder code is still a genuine distinct GTDB-defined
# lineage, and undercounting them would understate true taxonomic breadth.
# Script 5 excludes them only because it prints human-readable species
# labels; this script only ever counts distinct taxa.
#
# Section 1: Breadth per gene at each taxonomic rank (n taxa + % of all
#            classified taxa at that rank), long-format table + faceted plot
# Section 2: Phylum-level evenness (Pielou) vs breadth (n_genera) scatter

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggrepel)
library(vegan)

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
tax_ranks <- c("phylum", "family", "genus", "species")

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq, by = "bin_id")

gene_cols <- unique(df_long$gene)

# Universe size per rank: distinct classified taxa among ALL MIMAG bins
# (not just gene carriers) — the denominator for "% of taxa carrying gene".
n_total_by_rank <- set_names(tax_ranks) %>%
    map_int(~ n_distinct(bin_hq[[.x]], na.rm = TRUE))

cat("Classified taxa among bins at the active quality tier (breadth denominators):\n")
walk2(names(n_total_by_rank), n_total_by_rank, ~ cat(sprintf("  %-8s %d\n", .x, .y)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BREADTH PER GENE, PER RANK
# ══════════════════════════════════════════════════════════════════════════════

df_present <- df_long %>% filter(present)

gene_breadth <- map_dfr(tax_ranks, function(r) {
    df_present %>%
        filter(!is.na(.data[[r]])) %>%
        group_by(gene) %>%
        summarise(n_taxa = n_distinct(.data[[r]]), .groups = "drop") %>%
        mutate(rank = r, n_total = n_total_by_rank[[r]], pct_taxa = n_taxa / n_total)
})

n_carrier_bins <- df_present %>% count(gene, name = "n_carrier_bins")

gene_breadth_wide <- gene_breadth %>%
    select(gene, rank, n_taxa) %>%
    pivot_wider(names_from = rank, values_from = n_taxa, names_prefix = "n_", values_fill = 0) %>%
    left_join(n_carrier_bins, by = "gene") %>%
    mutate(n_carrier_bins = coalesce(n_carrier_bins, 0L)) %>%
    arrange(desc(n_genus))

write.csv2(gene_breadth_wide, file.path(out_dir, "gene_taxonomic_breadth.csv"), row.names = FALSE)
cat(sprintf("\nSaved gene_taxonomic_breadth.csv — %d genes, breadth at %s level\n",
            nrow(gene_breadth_wide), paste(tax_ranks, collapse = "/")))
cat(sprintf("  Broadest gene (by n_genus): %s (%d genera, %d species, %d carrier bins)\n",
            gene_breadth_wide$gene[1], gene_breadth_wide$n_genus[1],
            gene_breadth_wide$n_species[1], gene_breadth_wide$n_carrier_bins[1]))
narrowest <- gene_breadth_wide %>% slice_min(n_genus, n = 1, with_ties = FALSE)
cat(sprintf("  Narrowest gene (by n_genus): %s (%d genera, %d species, %d carrier bins)\n",
            narrowest$gene, narrowest$n_genus, narrowest$n_species, narrowest$n_carrier_bins))

gene_order_breadth <- gene_breadth_wide$gene

p_breadth <- gene_breadth %>%
    mutate(gene = factor(gene, levels = gene_order_breadth),
           rank = factor(rank, levels = tax_ranks)) %>%
    ggplot(aes(x = gene, y = pct_taxa)) +
    geom_col(fill = "#1F77B4FF", width = 0.6, alpha = 0.85) +
    facet_wrap(~ rank, ncol = 1,
               labeller = labeller(rank = ~ sprintf("%s (of %d classified)", str_to_title(.x), n_total_by_rank[.x]))) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "", y = "Classified taxa carrying gene (%)",
         title = "Taxonomic breadth per salt gene — HELIUS assemblies",
         subtitle = "Genes ordered by number of genera carrying them (bins at the active quality tier)") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9), strip.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "gene_taxonomic_breadth.pdf"), p_breadth, width = 9, height = 12, device = cairo_pdf)
cat("Saved: gene_taxonomic_breadth.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PHYLUM EVENNESS VS BREADTH
# ══════════════════════════════════════════════════════════════════════════════
# Pielou evenness (Shannon H / log(n_phyla)) of each gene's carrier bins
# across phyla: 1 = carrier bins spread perfectly evenly across the phyla
# that have it, closer to 0 = dominated by a single phylum despite touching
# several. Undefined (NA) for genes found in <=1 phylum, where "evenness"
# has no meaning.

phylum_counts_by_gene <- df_present %>%
    filter(!is.na(phylum)) %>%
    count(gene, phylum, name = "n_bins")

gene_evenness <- phylum_counts_by_gene %>%
    pivot_wider(names_from = phylum, values_from = n_bins, values_fill = 0) %>%
    column_to_rownames("gene") %>%
    as.matrix()

shannon_phylum <- vegan::diversity(gene_evenness, index = "shannon")
n_phyla_per_gene <- rowSums(gene_evenness > 0)

evenness_df <- tibble(
    gene = names(shannon_phylum),
    shannon_phylum = as.numeric(shannon_phylum),
    n_phyla = as.integer(n_phyla_per_gene)
) %>%
    mutate(pielou_phylum = if_else(n_phyla > 1, shannon_phylum / log(n_phyla), NA_real_))

gene_breadth_wide <- gene_breadth_wide %>%
    left_join(evenness_df %>% select(gene, pielou_phylum), by = "gene")

write.csv2(gene_breadth_wide, file.path(out_dir, "gene_taxonomic_breadth.csv"), row.names = FALSE)
cat("\nAdded pielou_phylum (phylum-level evenness of carrier bins) to gene_taxonomic_breadth.csv\n")

p_evenness <- gene_breadth_wide %>%
    filter(!is.na(pielou_phylum)) %>%
    ggplot(aes(x = n_genus, y = pielou_phylum, size = n_carrier_bins)) +
    geom_point(colour = "#08306B", alpha = 0.7) +
    geom_text_repel(aes(label = gene), size = 3, max.overlaps = 20, show.legend = FALSE) +
    scale_size_continuous(name = "Carrier bins", range = c(1, 8)) +
    labs(x = "Genera carrying gene (breadth)", y = "Phylum-level evenness (Pielou)",
         title = "Salt-gene taxonomic breadth vs. evenness across phyla — HELIUS assemblies",
         subtitle = "Evenness undefined (excluded) for genes found in <=1 phylum") +
    theme_Publication()

ggsave(file.path(out_dir, "gene_breadth_vs_evenness.pdf"), p_evenness, width = 9, height = 7.5, device = cairo_pdf)
cat("Saved: gene_breadth_vs_evenness.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
