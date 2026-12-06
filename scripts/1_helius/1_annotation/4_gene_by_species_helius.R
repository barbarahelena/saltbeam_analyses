# HELIUS salt-gene analysis — gene carriers by species
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins at the active quality tier (scripts/bin_quality.R, default HQ). Same treatment as
# scripts/1_helius/1_annotation/3_gene_by_genus_helius.R: Ward's D clustering
# on the per-gene-scaled profile, GTDB-Tk family colour strip.
#
# This is the top-30-by-carrier-count view. For the species carrying the
# MOST vs FEWEST distinct panel genes (breadth, not carrier count), see
# scripts/1_helius/1_annotation/5_species_richness_extremes_helius.R.

library(tidyverse)
library(ggthemes)
library(ggsci)
library(cowplot)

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
max_family_colours <- 50  # + "Other" = 51, pal_igv's limit

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq, by = "bin_id")

df_classified <- df_long %>% filter(present, !is.na(genus) | !is.na(phylum))

n_species <- sum(!is.na(bin_hq$species))

gene_by_species <- df_classified %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    group_by(gene, species_label) %>%
    summarise(n_assemblies = n(), mean_value = mean(value), .groups = "drop") %>%
    group_by(gene) %>%
    mutate(mean_value_scaled = scales::rescale(mean_value, to = c(0, 1))) %>%
    ungroup() %>%
    arrange(gene, desc(n_assemblies))

write.csv2(gene_by_species, file.path(out_dir, "gene_by_species.csv"), row.names = FALSE)
cat(sprintf("Saved gene_by_species.csv — %d gene x species carrier pairs (species-level calls: %d / %d bins)\n",
            nrow(gene_by_species), n_species, nrow(bin_hq)))

top_species <- gene_by_species %>%
    group_by(species_label) %>% summarise(total = sum(n_assemblies), .groups = "drop") %>%
    slice_max(total, n = 30) %>% pull(species_label)

clust_mat_species <- gene_by_species %>%
    filter(species_label %in% top_species) %>%
    select(gene, species_label, mean_value_scaled) %>%
    pivot_wider(names_from = gene, values_from = mean_value_scaled, values_fill = 0) %>%
    column_to_rownames("species_label") %>%
    as.matrix()

species_order <- rownames(clust_mat_species)[hclust(dist(clust_mat_species), method = "ward.D")$order]

species_family_raw <- df_classified %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    filter(species_label %in% top_species) %>%
    count(species_label, family) %>%
    group_by(species_label) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(species_label, family = coalesce(family, "Unclassified"))

species_top_families <- species_family_raw %>%
    count(family, sort = TRUE) %>%
    slice_head(n = max_family_colours) %>%
    pull(family)
species_has_other <- any(!species_family_raw$family %in% species_top_families)

species_family <- species_family_raw %>%
    mutate(family = if_else(family %in% species_top_families, family, "Other"))

species_family_levels  <- c(species_top_families, if (species_has_other) "Other")
species_family_palette <- setNames(
    c(pal_igv("default")(length(species_top_families)), if (species_has_other) "grey70"),
    species_family_levels)

cat(sprintf("\nClustered %d species (Ward's D, Euclidean distance on scaled gene profile) into %d GTDB-Tk families%s\n",
            length(species_order), length(species_top_families), if (species_has_other) " (+ Other)" else ""))

p_family_strip_species <- species_family %>%
    mutate(species_label = factor(species_label, levels = rev(species_order))) %>%
    ggplot(aes(x = 1, y = species_label, fill = family)) +
    geom_tile(colour = "white", width = 0.6) +
    scale_x_continuous(limits = c(0.6, 1.4), expand = c(0, 0)) +
    scale_fill_manual(values = species_family_palette, name = "Family", breaks = species_family_levels) +
    labs(x = NULL, y = NULL) +
    theme_Publication() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 10, face = "italic"),
          axis.line = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank())

# log10 fill, matching gene_by_genus.pdf — same reason: mean gene coverage
# spans orders of magnitude across genes, so a linear scale is dominated by
# the highest-coverage genes and flattens the rest to one shade.
p_species <- gene_by_species %>%
    filter(species_label %in% top_species) %>%
    mutate(species_label = factor(species_label, levels = rev(species_order))) %>%
    ggplot(aes(x = gene, y = species_label, fill = mean_value)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene coverage",
                         trans = "log10", labels = scales::label_number(big.mark = ",")) +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "", title = sprintf("Salt-gene carriers by species (top %d, HELIUS assemblies)", length(top_species))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10), panel.grid = element_blank())

combine_with_family_strip <- function(p_heatmap, p_strip, filename, width, main_height,
                                      strip_rel_width = 1, legend_height = 3) {
    heatmap_legend <- get_legend(p_heatmap)
    family_legend  <- get_legend(p_strip + guides(fill = guide_legend(ncol = 3)) +
                                  theme(legend.text = element_text(size = rel(0.6)),
                                        legend.key.size = unit(0.3, "cm")))

    p_heatmap_nl <- p_heatmap +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")
    p_strip_nl   <- p_strip + theme(legend.position = "none")

    main_row   <- plot_grid(p_strip_nl, p_heatmap_nl, ncol = 2, align = "h", axis = "tb",
                            rel_widths = c(strip_rel_width, 3))
    legend_row <- plot_grid(family_legend, heatmap_legend, ncol = 2, rel_widths = c(1.4, 1))
    # legend_height is an ABSOLUTE inches value, not a fraction of
    # main_height — see scripts/1_helius/1_annotation/3_gene_by_genus_helius.R
    # for why (fixed-fraction legend space left a big blank gap on tall pages).
    combined <- plot_grid(main_row, legend_row, ncol = 1, rel_heights = c(main_height, legend_height))

    ggsave(filename, combined, width = width, height = main_height + legend_height,
           device = cairo_pdf, limitsize = FALSE)
}

# strip_rel_width needs much more room than the genus plots — binomial
# species names (e.g. "Phascolarctobacterium_A succinatutens_B") run
# roughly 2x longer than genus names alone, and at the genus-plot ratio the
# tile was squeezed invisible again (checked directly against the render).
combine_with_family_strip(p_species, p_family_strip_species, file.path(out_dir, "gene_by_species.pdf"),
                          width = 14, main_height = max(7.5, 0.12 * length(top_species) + 1), strip_rel_width = 1.7)
cat("Saved: gene_by_species.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/5_species_richness_extremes_helius.R.")
