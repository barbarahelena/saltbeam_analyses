# HELIUS salt-gene analysis — prevalence & co-occurrence across assemblies
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv (gene x bin RPKM-like coverage) for the
# osmoadaptation gene panel. bins at the active quality tier (scripts/bin_quality.R, default HQ); see script 1's
# header for why depth isn't folded in here.
#
# Detector quality per family comes from scripts/detector_classes.R (the
# annotate-scale benchmark). Nothing is filtered on it; every gene carries its
# class, and only "clean" families support a prevalence number read as-is.
#
# Prevalence is reported against two denominators: per bin, and per distinct
# species. Bins re-sample abundant taxa across the 476 participant co-assemblies,
# so per-species is the denominator for claims about organisms.
#
# Section 1: Gene prevalence across assemblies
# Section 2: Gene co-occurrence within assemblies (Jaccard), pooled and by phylum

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

# No family is dropped: every one is reported carrying the direction its number
# can be read in. See scripts/detector_classes.R for the rule and why the old
# F1 gate on the per-read benchmark was the wrong scale.
source("scripts/detector_classes.R")
source("scripts/bin_quality.R")

detectors <- detector_table()
cls <- table(detectors$detector_class)
cat(sprintf("Detector classes: %s\n",
            paste(sprintf("%s=%d", names(cls), as.integer(cls)), collapse = ", ")))
cat(sprintf("NOT presence-safe (prevalence reads as an upper bound): %s\n",
            paste(sort(genes_unusable_for("presence")), collapse = ", ")))
cat(sprintf("NOT absence-safe (a zero may be a detector miss): %s\n",
            paste(sort(genes_unusable_for("absence")), collapse = ", ")))

bin_hq <- read_csv2(file.path(out_dir, "bin_annotation_merged.csv"), show_col_types = FALSE) %>%
    filter_bin_quality()

df_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    mutate(present = value > 0) %>%
    inner_join(bin_hq, by = "bin_id")

cat(sprintf("Assemblies in gene panel table with data at the active quality tier: %d / %d bins\n",
            n_distinct(df_long$bin_id), ncol(read_tsv("data/HELIUS/annotate_gene_counts.tsv", n_max = 0, show_col_types = FALSE)) - 1))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: GENE PREVALENCE ACROSS ASSEMBLIES
# ══════════════════════════════════════════════════════════════════════════════

# Two denominators, because they answer different questions and diverge for
# exactly the taxa that matter. Per-BIN prevalence weights abundant organisms:
# the HQ set is 476 participant co-assemblies of ~27 bins each, so abundant taxa
# are re-sampled across participants (UBA11524 in 165 bins, Escherichia in 97).
# Per-SPECIES prevalence counts each distinct taxon once and is the right
# denominator for any claim about organisms, not about assemblies.
named_species <- function(x) !is.na(x) & x != "" & x != "s__"
n_species_total <- n_distinct(df_long$species[named_species(df_long$species)])

gene_prevalence <- df_long %>%
    group_by(gene) %>%
    summarise(n_present = sum(present),
              n_total   = n(),
              n_species_present = n_distinct(species[present & named_species(species)]),
              .groups = "drop") %>%
    mutate(prevalence         = n_present / n_total,
           n_species_total    = n_species_total,
           prevalence_species = n_species_present / n_species_total) %>%
    annotate_detector_class("gene") %>%
    arrange(desc(prevalence))

write.csv2(gene_prevalence, file.path(out_dir, "gene_prevalence.csv"), row.names = FALSE)
cat(sprintf("Saved gene_prevalence.csv — %d genes\n", n_distinct(gene_prevalence$gene)))

gene_order <- gene_prevalence$gene

p_prev <- gene_prevalence %>%
    mutate(gene = factor(gene, levels = gene_order)) %>%
    mutate(detector_class = factor(detector_class,
               levels = c("clean", "presence_safe", "absence_safe",
                          "specificity_untested", "neither"))) %>%
    ggplot(aes(x = gene, y = prevalence, fill = detector_class)) +
    geom_col(width = 0.6, alpha = 0.9) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = c(clean = "#1F77B4FF", presence_safe = "#2CA02CFF",
                                 absence_safe = "#FF7F0EFF",
                                 specificity_untested = "#9467BDFF",
                                 neither = "#BBBBBBFF"),
                      drop = FALSE, name = "Detector") +
    labs(x = "", y = "Assemblies carrying gene (%)",
         title = "Osmoadaptation gene prevalence across HELIUS assemblies",
         subtitle = sprintf(paste0("bins at the active quality tier (n = %d). Bars are shaded by what the ",
                                   "number supports:\nonly 'clean' reads as prevalence; ",
                                   "'absence_safe' and 'neither' are inflated by paralogs."),
                            n_distinct(df_long$bin_id))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "gene_prevalence.pdf"), p_prev, width = 8, height = 5.5, device = cairo_pdf)
cat("Saved: gene_prevalence.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: GENE CO-OCCURRENCE WITHIN ASSEMBLIES (JACCARD)
# ══════════════════════════════════════════════════════════════════════════════

pres_wide <- df_long %>%
    select(bin_id, gene, present) %>%
    pivot_wider(names_from = gene, values_from = present, values_fill = FALSE)

gene_cols <- setdiff(names(pres_wide), "bin_id")

pres_active <- pres_wide %>% filter(if_any(all_of(gene_cols), identity))
cat(sprintf("\nAssemblies carrying >=1 salt gene: %d / %d\n", nrow(pres_active), nrow(pres_wide)))

pres_mat <- as.matrix(pres_active[, gene_cols])
storage.mode(pres_mat) <- "double"

jaccard <- function(a, b) {
    inter <- sum(a > 0 & b > 0)
    union <- sum(a > 0 | b > 0)
    if (union == 0) return(NA_real_)
    inter / union
}

jacc_mat <- outer(gene_cols, gene_cols, Vectorize(function(g1, g2) jaccard(pres_mat[, g1], pres_mat[, g2])))
dimnames(jacc_mat) <- list(gene_cols, gene_cols)

jacc_df <- as.data.frame(jacc_mat) %>%
    rownames_to_column("gene1") %>%
    pivot_longer(-gene1, names_to = "gene2", values_to = "jaccard")

write.csv2(jacc_df, file.path(out_dir, "gene_cooccurrence.csv"), row.names = FALSE)
cat("Saved gene_cooccurrence.csv\n")

p_jacc <- jacc_df %>%
    mutate(gene1 = factor(gene1, levels = gene_cols), gene2 = factor(gene2, levels = gene_cols)) %>%
    ggplot(aes(x = gene1, y = gene2, fill = jaccard)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1), name = "Jaccard") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    labs(x = "", y = "", title = "Salt-gene co-occurrence within HELIUS assemblies") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_cooccurrence.pdf"), p_jacc, width = 10, height = 9, device = cairo_pdf)
cat("Saved: gene_cooccurrence.pdf\n")

# ── Stratified by phylum ────────────────────────────────────────────────────
min_n_phylum <- 10

pres_wide_tax <- pres_wide %>% left_join(bin_hq %>% select(bin_id, phylum), by = "bin_id")

phylum_counts_active <- pres_wide_tax %>% filter(!is.na(phylum)) %>% count(phylum, name = "n_assemblies")
phyla_keep <- phylum_counts_active %>% filter(n_assemblies >= min_n_phylum) %>% pull(phylum)

cat(sprintf("\nPhyla with >=%d classified assemblies: %s\n", min_n_phylum, paste(phyla_keep, collapse = ", ")))

compute_jaccard_df <- function(df, gene_cols) {
    active <- df %>% filter(if_any(all_of(gene_cols), identity))
    if (nrow(active) < 2) return(NULL)
    mat <- as.matrix(active[, gene_cols])
    storage.mode(mat) <- "double"
    jm <- outer(gene_cols, gene_cols, Vectorize(function(g1, g2) jaccard(mat[, g1], mat[, g2])))
    dimnames(jm) <- list(gene_cols, gene_cols)
    as.data.frame(jm) %>%
        rownames_to_column("gene1") %>%
        pivot_longer(-gene1, names_to = "gene2", values_to = "jaccard") %>%
        mutate(n_assemblies = nrow(active))
}

jacc_by_phylum <- map_dfr(phyla_keep, function(p) {
    res <- compute_jaccard_df(pres_wide_tax %>% filter(phylum == p), gene_cols)
    if (is.null(res)) return(NULL)
    res %>% mutate(phylum = p, .before = 1)
})

write.csv2(jacc_by_phylum, file.path(out_dir, "gene_cooccurrence_by_phylum.csv"), row.names = FALSE)
cat("Saved gene_cooccurrence_by_phylum.csv\n")

p_jacc_phylum <- jacc_by_phylum %>%
    mutate(gene1 = factor(gene1, levels = gene_cols), gene2 = factor(gene2, levels = gene_cols),
           phylum_lab = sprintf("%s (n=%d)", phylum, n_assemblies)) %>%
    ggplot(aes(x = gene1, y = gene2, fill = jaccard)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1), name = "Jaccard") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"), title.position = "top")) +
    facet_wrap(~ phylum_lab, ncol = 2) +
    labs(x = "", y = "", title = "Salt-gene co-occurrence within HELIUS assemblies, by phylum") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.75)),
          axis.text.y = element_text(size = rel(0.75)), panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_cooccurrence_by_phylum.pdf"), p_jacc_phylum,
       width = 15, height = ceiling(length(phyla_keep) / 2) * 5, device = cairo_pdf)
cat("Saved: gene_cooccurrence_by_phylum.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/3_gene_by_genus_helius.R.")
