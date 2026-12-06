# HELIUS salt-gene analysis — gene carriers by genus
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins at the active quality tier (scripts/bin_quality.R, default HQ).
#
# Genera are ordered by hierarchical clustering (Ward's D) on their
# per-gene-scaled coverage profile, with a GTDB-Tk family colour strip next
# to the genus names so you can check by eye whether the data-driven
# clustering tracks known taxonomy or cuts across it.
#
# Section 1: Top 100 genera by carrier count — raw (log10) and per-gene-scaled fill
# Section 2: All classified genera, no top-N cap

library(tidyverse)
library(ggthemes)
library(ggsci)
library(cowplot)  # aligns the family colour strip against the heatmap panel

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

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq, by = "bin_id")

gene_cols <- setdiff(unique(df_long$gene), character(0))

df_classified <- df_long %>% filter(present, !is.na(genus) | !is.na(phylum))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: TOP 100 GENERA
# ══════════════════════════════════════════════════════════════════════════════

gene_by_genus <- df_classified %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    group_by(gene, genus) %>%
    summarise(n_assemblies = n(), mean_value = mean(value), .groups = "drop") %>%
    group_by(gene) %>%
    mutate(mean_value_scaled = scales::rescale(mean_value, to = c(0, 1))) %>%
    ungroup() %>%
    arrange(gene, desc(n_assemblies))

write.csv2(gene_by_genus, file.path(out_dir, "gene_by_genus.csv"), row.names = FALSE)
cat(sprintf("Saved gene_by_genus.csv — %d gene x genus carrier pairs\n", nrow(gene_by_genus)))
cat("  mean_value: mean per-bin RPKM-like gene coverage (annotate_gene_counts.tsv), among carrier bins of that genus\n")
cat("  mean_value_scaled: mean_value min-max rescaled to [0,1] within each gene — for comparing patterns ACROSS genes, not absolute magnitude\n")

top_genera <- gene_by_genus %>%
    group_by(genus) %>% summarise(total = sum(n_assemblies), .groups = "drop") %>%
    slice_max(total, n = 100) %>% pull(genus)

# ── Cluster genera by gene-carriage profile, annotate with GTDB-Tk family ─────
clust_mat <- gene_by_genus %>%
    filter(genus %in% top_genera) %>%
    select(gene, genus, mean_value_scaled) %>%
    pivot_wider(names_from = gene, values_from = mean_value_scaled, values_fill = 0) %>%
    column_to_rownames("genus") %>%
    as.matrix()

genus_order <- rownames(clust_mat)[hclust(dist(clust_mat), method = "ward.D")$order]

genus_family <- df_classified %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    filter(genus %in% top_genera) %>%
    count(genus, family) %>%
    group_by(genus) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(genus, family = coalesce(family, "Unclassified"))

max_family_colours <- 50  # + "Other" = 51, pal_igv's limit

family_levels  <- genus_family %>% count(family, sort = TRUE) %>% pull(family)
family_palette <- setNames(pal_igv("default")(length(family_levels)), family_levels)
cat(sprintf("\nClustered %d genera (Ward's D, Euclidean distance on scaled gene profile) into %d GTDB-Tk families\n",
            length(genus_order), length(family_levels)))

p_family_strip <- genus_family %>%
    mutate(genus = factor(genus, levels = rev(genus_order))) %>%
    ggplot(aes(x = 1, y = genus, fill = family)) +
    geom_tile(colour = "white", width = 0.6) +
    scale_x_continuous(limits = c(0.6, 1.4), expand = c(0, 0)) +
    scale_fill_manual(values = family_palette, name = "Family", breaks = family_levels) +
    labs(x = NULL, y = NULL) +
    theme_Publication() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 10),
          axis.line = element_blank(),
          # panel.grid alone doesn't override theme_Publication's explicit
          # panel.grid.major/minor — both must be blanked directly, or the
          # grid still bleeds through behind the bar.
          panel.grid.major = element_blank(), panel.grid.minor = element_blank())

# Combines a heatmap with the shared family strip (genus names live on the
# strip's axis; the heatmap panel drops its own y-axis text to avoid
# duplicating them). Legends are pulled out and stacked underneath rather
# than left in place — with dozens of families, an in-panel legend next to
# the (necessarily narrow) strip squeezed the colour tiles down to nothing.
# pal_igv tops out at 51 distinct colours, so top_genera must stay small
# enough to keep the family count under that — checked at n=100 (44
# families); above ~n=120-150 families would start repeating colours.
combine_with_family_strip <- function(p_heatmap, p_strip, filename, width, main_height,
                                      strip_rel_width = 1, legend_height = 3) {
    heatmap_legend <- get_legend(p_heatmap)
    family_legend  <- get_legend(p_strip + guides(fill = guide_legend(ncol = 3)) +
                                  theme(legend.text = element_text(size = rel(0.6)),
                                        legend.key.size = unit(0.3, "cm")))

    p_heatmap_nl <- p_heatmap +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")
    p_strip_nl   <- p_strip + theme(legend.position = "none")

    # rel_widths must give the strip's long genus-name labels enough absolute
    # room, or the (very narrow) tile column gets squeezed to zero width and
    # renders as invisible — checked directly against the rendered PDF.
    main_row   <- plot_grid(p_strip_nl, p_heatmap_nl, ncol = 2, align = "h", axis = "tb",
                            rel_widths = c(strip_rel_width, 3))
    legend_row <- plot_grid(family_legend, heatmap_legend, ncol = 2, rel_widths = c(1.4, 1))
    # legend_height is an ABSOLUTE inches value, not a fraction of main_height
    # — the legend's own content size (51 families / 3 cols + a colorbar)
    # doesn't grow with the number of genera plotted, so a fixed fraction
    # (the previous c(1, 0.22) split) left a huge blank gap under the legend
    # on the tall all-genera page (rel_heights still just takes a ratio, so
    # passing raw inches for both sides works the same as normalized values).
    combined <- plot_grid(main_row, legend_row, ncol = 1, rel_heights = c(main_height, legend_height))

    # limitsize=FALSE: Section 2 (all genera) is taller than ggsave's
    # 50-inch default guard — one row per genus, by necessity.
    ggsave(filename, combined, width = width, height = main_height + legend_height,
           device = cairo_pdf, limitsize = FALSE)
}

# Raw mean gene coverage, log10-scaled fill — genes differ by orders of
# magnitude in typical RPKM-like coverage, so a linear colour scale is
# dominated by the highest-coverage genes and flattens the rest to one
# shade. log10 keeps every gene on the SAME absolute-coverage scale (unlike
# the per-gene-scaled plot below) while compressing the range to legible.
p_genus <- gene_by_genus %>%
    filter(genus %in% top_genera) %>%
    mutate(genus = factor(genus, levels = rev(genus_order))) %>%
    ggplot(aes(x = gene, y = genus, fill = mean_value)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene coverage",
                         trans = "log10", labels = scales::label_number(big.mark = ",")) +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "", title = sprintf("Salt-gene carriers by genus (top %d, HELIUS assemblies)", length(top_genera))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10), panel.grid = element_blank())

combine_with_family_strip(p_genus, p_family_strip, file.path(out_dir, "gene_by_genus.pdf"),
                          width = 10, main_height = max(7.5, 0.12 * length(top_genera) + 1), strip_rel_width = 1.1)
cat("Saved: gene_by_genus.pdf\n")

# Per-gene scaled fill (0-1 min-max within each gene's own column) — shows
# which genera carry each gene at THAT GENE'S relatively high vs low
# coverage, independent of how its absolute coverage compares to other
# genes. Complements the log10 heatmap above (same absolute scale, all
# genes) instead of replacing it.
p_genus_scaled <- gene_by_genus %>%
    filter(genus %in% top_genera) %>%
    mutate(genus = factor(genus, levels = rev(genus_order))) %>%
    ggplot(aes(x = gene, y = genus, fill = mean_value_scaled)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1),
                         name = "Relative coverage\n(scaled per gene)") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "", title = sprintf("Salt-gene carriers by genus (top %d, HELIUS assemblies)", length(top_genera))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10), panel.grid = element_blank())

combine_with_family_strip(p_genus_scaled, p_family_strip, file.path(out_dir, "gene_by_genus_scaled.pdf"),
                          width = 10, main_height = max(7.5, 0.12 * length(top_genera) + 1), strip_rel_width = 1.1)
cat("Saved: gene_by_genus_scaled.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: ALL CLASSIFIED GENERA, NO TOP-N CAP
# ══════════════════════════════════════════════════════════════════════════════
# Families beyond the 50 most common (by genus count) are bucketed into
# "Other" (grey) — pal_igv only has 51 distinct colours, and with ALL
# genera in play the family count blows well past that. One row per genus
# makes this a very tall PDF by necessity; that's inherent to plotting
# every genus, not a bug.

clust_mat_all <- gene_by_genus %>%
    select(gene, genus, mean_value_scaled) %>%
    pivot_wider(names_from = gene, values_from = mean_value_scaled, values_fill = 0) %>%
    column_to_rownames("genus") %>%
    as.matrix()

genus_order_all <- rownames(clust_mat_all)[hclust(dist(clust_mat_all), method = "ward.D")$order]

genus_family_all_raw <- df_classified %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    count(genus, family) %>%
    group_by(genus) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(genus, family = coalesce(family, "Unclassified"))

top_families <- genus_family_all_raw %>%
    count(family, sort = TRUE) %>%
    slice_head(n = max_family_colours) %>%
    pull(family)

genus_family_all <- genus_family_all_raw %>%
    mutate(family = if_else(family %in% top_families, family, "Other"))

family_levels_all  <- c(top_families, "Other")
family_palette_all <- setNames(c(pal_igv("default")(length(top_families)), "grey70"), family_levels_all)

cat(sprintf("\nAll-genera heatmap: %d genera, %d families shown distinctly, %d families bucketed as \"Other\"\n",
            length(genus_order_all), length(top_families),
            n_distinct(genus_family_all_raw$family) - length(top_families)))

p_family_strip_all <- genus_family_all %>%
    mutate(genus = factor(genus, levels = rev(genus_order_all))) %>%
    ggplot(aes(x = 1, y = genus, fill = family)) +
    # Much narrower tile/limits than the top-N strip (width=0.6, limits
    # 0.6-1.4): the 4pt axis text here needs far less absolute column width
    # than the top-N plot's 10pt text, so the same strip_rel_width leaves a
    # bigger leftover panel — without shrinking the tile geometry too, that
    # leftover space renders as a much wider bar (checked against render).
    geom_tile(colour = "white", width = 0.09) +
    scale_x_continuous(limits = c(0.85, 1.15), expand = c(0, 0)) +
    scale_fill_manual(values = family_palette_all, name = "Family", breaks = family_levels_all) +
    labs(x = NULL, y = NULL) +
    theme_Publication() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
          axis.line = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 4))

p_genus_scaled_all <- gene_by_genus %>%
    mutate(genus = factor(genus, levels = rev(genus_order_all))) %>%
    ggplot(aes(x = gene, y = genus, fill = mean_value_scaled)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1),
                         name = "Relative coverage\n(scaled per gene)") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "",
         title = sprintf("Salt-gene carriers by genus (all %d classified genera, HELIUS assemblies)",
                          length(genus_order_all))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9), panel.grid = element_blank())
    # axis.text.y intentionally left at theme_Publication's default — combine_with_family_strip
    # blanks the heatmap's own y-axis text regardless (genus labels live on the strip instead).

# Smaller page format than a naive 1-row-per-genus figure would need — 4pt
# genus labels and a compressed row height, matched down from the top-N
# plots above by the same ~0.6x factor so the two are visually consistent.
combine_with_family_strip(p_genus_scaled_all, p_family_strip_all,
                          file.path(out_dir, "gene_by_genus_scaled_all.pdf"),
                          width = 10, main_height = max(10, 0.10 * length(genus_order_all) + 1),
                          strip_rel_width = 1.1)
cat("Saved: gene_by_genus_scaled_all.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/4_gene_by_species_helius.R.")
