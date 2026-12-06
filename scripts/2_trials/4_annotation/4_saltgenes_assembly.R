# Combined SALT-3 + BEAM salt-gene analysis — per assembly (MAG)
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# annotate_gene_counts.tsv (gene x bin) is study-specific: SALT-3 and BEAM have
# separate co-assemblies, so bin IDs are disjoint between studies. "Pooling"
# here means concatenating both studies' bin tables (long format, tagged by
# study), not per-participant statistics.
#
# Descriptive gene-panel profiling only. Depth response, meta-analysis taxon
# matching, and the gene/class heatmaps built from that matching are in
# scripts/2_trials/4_annotation/4b_saltgenes_metaanalysis_depth.R.
#
# Section 1: Gene prevalence across assemblies (overall + by study)
# Section 2: Gene co-occurrence within assemblies (Jaccard), pooled and
#            stratified by phylum
# Section 3: Gene carriers by taxonomy (GTDB-Tk), classified bins only
#            (genus-level and species-level overviews)
# Section 4: Taxa carrying none of the core (dedicated) salt genes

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

out_dir <- "results/2_trials/combined/saltgenes_assembly"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════

# ── Gene x assembly tables, long format, tagged by study ──────────────────────
# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built the counts: v11 for SALT-3 and
# BEAM, read as the 31 units v11 reports (read_annotate_units()).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
use_annotate_refdb("v11")
genes_excluded <- character(0)

read_gene_assembly <- function(cohort, study_name) {
    read_annotate_units(cohort) %>%
        pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
        filter(!gene %in% genes_excluded) %>%
        mutate(study = study_name)
}

genes_salt <- read_gene_assembly("SALT", "SALT3")
genes_beam <- read_gene_assembly("BEAM", "BEAM")

df_long <- bind_rows(genes_salt, genes_beam) %>%
    mutate(present = value > 0)

n_bins_salt <- n_distinct(genes_salt$bin_id)
n_bins_beam <- n_distinct(genes_beam$bin_id)
cat(sprintf("Assemblies: %d total  |  SALT3: %d  |  BEAM: %d\n",
            n_bins_salt + n_bins_beam, n_bins_salt, n_bins_beam))
report_detector_classes()

# ── GTDB-Tk taxonomy, tagged by study ──────────────────────────────────────────
tax_ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")

read_taxonomy <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        transmute(
            bin_id = str_remove(user_genome, "\\.fa$"),
            study  = study_name,
            classification
        ) %>%
        separate(classification, into = tax_ranks, sep = ";", fill = "right", remove = TRUE) %>%
        mutate(across(all_of(tax_ranks), ~ na_if(str_remove(.x, "^[a-z]__"), "")))
}

tax_salt <- read_taxonomy("data/SALT/gtdbtk_dastool_bins.bac120.summary.tsv", "SALT3")
tax_beam <- read_taxonomy("data/BEAM/gtdbtk_summary.tsv", "BEAM")
taxonomy <- bind_rows(tax_salt, tax_beam)

n_classified_salt <- sum(!is.na(tax_salt$genus) | !is.na(tax_salt$phylum))
n_classified_beam <- sum(!is.na(tax_beam$genus) | !is.na(tax_beam$phylum))
cat(sprintf("Classified assemblies (GTDB-Tk): SALT3 %d/%d  |  BEAM %d/%d\n",
            n_classified_salt, nrow(tax_salt), n_classified_beam, nrow(tax_beam)))

df_long <- df_long %>% left_join(taxonomy, by = c("bin_id", "study"))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: GENE PREVALENCE ACROSS ASSEMBLIES
# ══════════════════════════════════════════════════════════════════════════════

prev_overall <- df_long %>%
    group_by(gene) %>%
    summarise(n_present = sum(present), n_total = n(), .groups = "drop") %>%
    mutate(prevalence = n_present / n_total, study = "Overall")

prev_by_study <- df_long %>%
    group_by(gene, study) %>%
    summarise(n_present = sum(present), n_total = n(), .groups = "drop") %>%
    mutate(prevalence = n_present / n_total)

gene_prevalence <- bind_rows(prev_by_study, prev_overall) %>%
    arrange(desc(study == "Overall"), desc(prevalence))

write.csv2(gene_prevalence, file.path(out_dir, "gene_prevalence.csv"), row.names = FALSE)
cat(sprintf("\nSaved gene_prevalence.csv — %d genes\n", n_distinct(gene_prevalence$gene)))

gene_order <- prev_overall %>% arrange(desc(prevalence)) %>% pull(gene)

p_prev <- prev_by_study %>%
    mutate(gene = factor(gene, levels = gene_order)) %>%
    ggplot(aes(x = gene, y = prevalence, fill = study)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
    scale_fill_manual(values = c("SALT3" = "#1F77B4FF", "BEAM" = "#FF7F0EFF"), name = "Study") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "", y = "Assemblies carrying gene (%)",
         title = "Salt-gene prevalence across assemblies") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "gene_prevalence.pdf"), p_prev,
       width = 8, height = 5.5, device = cairo_pdf)
cat("Saved: gene_prevalence.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: GENE CO-OCCURRENCE WITHIN ASSEMBLIES (JACCARD)
# ══════════════════════════════════════════════════════════════════════════════

pres_wide <- df_long %>%
    select(bin_id, study, gene, present) %>%
    pivot_wider(names_from = gene, values_from = present, values_fill = FALSE)

gene_cols <- setdiff(names(pres_wide), c("bin_id", "study"))

# Restrict to bins carrying >=1 salt gene — empty bins add no co-occurrence signal
pres_active <- pres_wide %>% filter(if_any(all_of(gene_cols), identity))
cat(sprintf("\nAssemblies carrying >=1 salt gene: %d / %d\n",
            nrow(pres_active), nrow(pres_wide)))

pres_mat <- as.matrix(pres_active[, gene_cols])
storage.mode(pres_mat) <- "double"

jaccard <- function(a, b) {
    inter <- sum(a > 0 & b > 0)
    union <- sum(a > 0 | b > 0)
    if (union == 0) return(NA_real_)
    inter / union
}

jacc_mat <- outer(gene_cols, gene_cols, Vectorize(function(g1, g2)
    jaccard(pres_mat[, g1], pres_mat[, g2])))
dimnames(jacc_mat) <- list(gene_cols, gene_cols)

jacc_df <- as.data.frame(jacc_mat) %>%
    rownames_to_column("gene1") %>%
    pivot_longer(-gene1, names_to = "gene2", values_to = "jaccard")

write.csv2(jacc_df, file.path(out_dir, "gene_cooccurrence.csv"), row.names = FALSE)
cat("Saved gene_cooccurrence.csv\n")

p_jacc <- jacc_df %>%
    mutate(gene1 = factor(gene1, levels = gene_cols),
           gene2 = factor(gene2, levels = gene_cols)) %>%
    ggplot(aes(x = gene1, y = gene2, fill = jaccard)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"),
                         limits = c(0, 1), name = "Jaccard") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                 title.position = "top")) +
    labs(x = "", y = "", title = "Salt-gene co-occurrence within assemblies") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_cooccurrence.pdf"), p_jacc,
       width = 10, height = 9, device = cairo_pdf)
cat("Saved: gene_cooccurrence.pdf\n")

# ── Stratified by phylum ────────────────────────────────────────────────────
# Pooling all assemblies can make co-occurrence look like it reflects gene
# biology when it's really just "these genes travel together because they're
# both common in Bacillota". Stratifying by phylum checks whether the
# co-occurrence pattern holds within a lineage. Phyla with too few classified
# assemblies for a stable Jaccard estimate are dropped.
min_n_phylum <- 10

pres_wide_tax <- pres_wide %>%
    left_join(taxonomy %>% select(bin_id, study, phylum), by = c("bin_id", "study"))

phylum_counts <- pres_wide_tax %>% filter(!is.na(phylum)) %>% count(phylum, name = "n_assemblies")
phyla_keep    <- phylum_counts %>% filter(n_assemblies >= min_n_phylum) %>% pull(phylum)

cat(sprintf("\nPhyla with >=%d classified assemblies: %s\n",
            min_n_phylum, paste(phyla_keep, collapse = ", ")))
cat(sprintf("Phyla dropped (<%d assemblies): %s\n",
            min_n_phylum, paste(setdiff(phylum_counts$phylum, phyla_keep), collapse = ", ")))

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
    mutate(gene1 = factor(gene1, levels = gene_cols),
           gene2 = factor(gene2, levels = gene_cols),
           phylum_lab = sprintf("%s (n=%d)", phylum, n_assemblies)) %>%
    ggplot(aes(x = gene1, y = gene2, fill = jaccard)) +
    geom_tile(colour = "white") +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"),
                         limits = c(0, 1), name = "Jaccard") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                 title.position = "top")) +
    facet_wrap(~ phylum_lab, ncol = 2) +
    labs(x = "", y = "", title = "Salt-gene co-occurrence within assemblies, by phylum") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = rel(0.75)),
          axis.text.y = element_text(size = rel(0.75)),
          panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_cooccurrence_by_phylum.pdf"), p_jacc_phylum,
       width = 15, height = 21, device = cairo_pdf)
cat("Saved: gene_cooccurrence_by_phylum.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: GENE CARRIERS BY TAXONOMY (classified assemblies only)
# ══════════════════════════════════════════════════════════════════════════════

df_classified <- df_long %>% filter(present, !is.na(genus) | !is.na(phylum))

gene_by_genus <- df_classified %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    group_by(gene, genus) %>%
    summarise(n_assemblies = n(), mean_value = mean(value), .groups = "drop") %>%
    arrange(gene, desc(n_assemblies))

write.csv2(gene_by_genus, file.path(out_dir, "gene_by_genus.csv"), row.names = FALSE)
cat(sprintf("\nSaved gene_by_genus.csv — %d gene x genus carrier pairs (classified assemblies only: SALT3 %d/%d, BEAM %d/%d)\n",
            nrow(gene_by_genus), n_classified_salt, nrow(tax_salt), n_classified_beam, nrow(tax_beam)))

# Top carrier genera per gene, for a readable heatmap
top_genera <- gene_by_genus %>%
    group_by(genus) %>%
    summarise(total = sum(n_assemblies), .groups = "drop") %>%
    slice_max(total, n = 30) %>%
    pull(genus)

p_genus <- gene_by_genus %>%
    filter(genus %in% top_genera) %>%
    ggplot(aes(x = gene, y = genus, fill = mean_value)) +
    geom_tile(colour = "white") +
    scale_y_discrete(limits = rev) +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene count",
                         labels = scales::label_number(big.mark = ",")) +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                 title.position = "top")) +
    labs(x = "", y = "",
         title = "Salt-gene carriers by genus (top 30, classified assemblies)") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_by_genus.pdf"), p_genus,
       width = 10, height = 11, device = cairo_pdf)
cat("Saved: gene_by_genus.pdf\n")

# ── Species-level overview ─────────────────────────────────────────────────────
# Species-level GTDB-Tk assignment is sparser than genus, so bins with a genus
# but no species call fall back to "Genus sp." instead of being dropped.
n_species_salt <- sum(!is.na(tax_salt$species))
n_species_beam <- sum(!is.na(tax_beam$species))

gene_by_species <- df_classified %>%
    mutate(species_label = case_when(
        !is.na(species) ~ species,
        !is.na(genus)   ~ paste0(genus, " sp."),
        TRUE            ~ paste0("Unclassified (", phylum, ")")
    )) %>%
    group_by(gene, species_label) %>%
    summarise(n_assemblies = n(), mean_value = mean(value), .groups = "drop") %>%
    arrange(gene, desc(n_assemblies))

write.csv2(gene_by_species, file.path(out_dir, "gene_by_species.csv"), row.names = FALSE)
cat(sprintf("Saved gene_by_species.csv — %d gene x species carrier pairs (species-level calls: SALT3 %d/%d, BEAM %d/%d)\n",
            nrow(gene_by_species), n_species_salt, nrow(tax_salt), n_species_beam, nrow(tax_beam)))

top_species <- gene_by_species %>%
    group_by(species_label) %>%
    summarise(total = sum(n_assemblies), .groups = "drop") %>%
    slice_max(total, n = 30) %>%
    pull(species_label)

p_species <- gene_by_species %>%
    filter(species_label %in% top_species) %>%
    ggplot(aes(x = gene, y = species_label, fill = mean_value)) +
    geom_tile(colour = "white") +
    scale_y_discrete(limits = rev) +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), name = "Mean gene count",
                         labels = scales::label_number(big.mark = ",")) +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                 title.position = "top")) +
    labs(x = "", y = "",
         title = "Salt-gene carriers by species (top 30, classified assemblies)") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(face = "italic"),
          panel.grid = element_blank())

ggsave(file.path(out_dir, "gene_by_species.pdf"), p_species,
       width = 10, height = 11, device = cairo_pdf)
cat("Saved: gene_by_species.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: TAXA CARRYING NONE OF THE SALT GENES
# ══════════════════════════════════════════════════════════════════════════════
# galE and murB are excluded here: both are core housekeeping genes (UDP-glucose
# epimerase and peptidoglycan synthesis respectively, not salt-specific) and
# remain the two most prevalent genes in the expanded panel (90% and 79% of
# assemblies). The next-most-prevalent genes — trkA (72%), mscL (68%), mazG
# (53%) — are genuine osmoadaptation genes despite also being common, so they
# stay in the core set. Including galE/murB would make almost every taxon
# trivially count as a "carrier", masking taxa that actually lack dedicated
# osmoadaptation genes.
#
# core_genes and the gene_class_map functional-class grouping defined below are
# reused (redefined identically) in 4b_saltgenes_metaanalysis_depth.R.

core_genes <- setdiff(gene_cols, c("galE", "murB"))

bin_core <- df_long %>%
    filter(!is.na(genus) | !is.na(phylum)) %>%
    group_by(bin_id, study, genus, phylum, species) %>%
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

cat(sprintf("\nTaxa carrying none of the core salt genes (galE + murB excluded, %d genes checked):\n",
            length(core_genes)))
cat(sprintf("  Genera:  %d / %d have no core salt gene in any of their assemblies\n",
            nrow(genus_absent), nrow(genus_summary)))
cat(sprintf("  Species: %d / %d have no core salt gene in any of their assemblies\n",
            nrow(species_absent), nrow(species_summary)))
cat("Saved: genera_without_salt_genes.csv, species_without_salt_genes.csv\n")

message("\nDone. All outputs written to ", out_dir, "/")
message("Continue with scripts/2_trials/4_annotation/4b_saltgenes_metaanalysis_depth.R for depth response and meta-analysis taxon matching.")
