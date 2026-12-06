# HELIUS salt-gene analysis — species- and genus-level carrier catalogue
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads bin_annotation_merged.csv (scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R
# — run that first) for bin-level quality/taxonomy, joined against
# annotate_gene_counts.tsv for the osmoadaptation gene panel. MIMAG-quality
# bins at the active quality tier (scripts/bin_quality.R, default HQ), same filter as scripts 2-4/6-8.
#
# PURPOSE — this is a lookup table, not an analysis. It answers "does taxon T
# typically carry gene G?" so that analyses whose exposure is per-sample
# MetaPhlAn abundance (which has no bin-level resolution) can build a
# carrier-taxa adjustment term. Its consumer is the carrier-adjusted
# sensitivity model for the HELIUS gene-outcome analyses: any gene whose
# association survives adjustment for the summed abundance of its carrier
# taxa is harder to dismiss as a taxon shift wearing the gene's name.
# HELIUS is the single reference catalogue for all cohorts — the trials
# inherit it instead of defining carriers from their own, far smaller,
# assembly sets.
#
# CARRIER RULE — a taxon is a carrier of a gene when the gene is present in
# >=50% of that taxon's MIMAG-HQ bins, and the taxon has at least 2 such bins.
# Taxa below the bin floor are left UNCLASSIFIED (carrier = NA), deliberately
# not called non-carriers: a singleton bin's "gene absent" is one annotation
# away from noise, and lumping those in with true non-carriers would bias the
# adjustment set. The floor costs little — see the coverage figures printed by
# Section 1 — because it mostly removes singleton species, not bins.
#
# The floor and the >=50% rule interact at exactly 2 bins, where carriage can
# only be 0, 0.5 or 1 and ">=50%" lets a single carrying bin make the call.
# Section 2 quantifies how much that matters (how many 2-bin pairs sit exactly
# at 0.5, and how many calls a strict >50% rule would flip) so the choice is
# documented, not assumed.
#
# The `housekeeping` flag is now empty for every gene. galE and murB carried it
# and were dropped from carrier counts on that basis, which was wrong: they are
# in the panel, with mazG, because the galE/murB/mazG combination is reported
# to induce osmoadaptation. They are counted like any other family. The column
# stays so downstream readers keep working, and so the change is visible as a
# change instead of a vanished column.
#
# Section 1: Species-level carrier catalogue
# Section 2: Sensitivity of the call to the bin floor and the 50% rule
# Section 3: Genus-level catalogue (fallback for taxonomy-matching failures)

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

min_taxon_bins <- 2    # taxa with fewer MIMAG-HQ bins are left unclassified
min_carriage   <- 0.5  # fraction of a taxon's bins carrying the gene

housekeeping_genes <- character(0)   # see the header: no family is a control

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

report_detector_classes(unique(df_long$gene))
cat(sprintf("MIMAG-HQ bins in the gene panel table: %d | genes retained: %d\n",
            n_distinct(df_long$bin_id), n_distinct(df_long$gene)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SPECIES-LEVEL CARRIER CATALOGUE
# ══════════════════════════════════════════════════════════════════════════════

# One row per taxon x gene. carrier is NA below the bin floor (see header).
build_catalogue <- function(df, rank_col) {
    df %>%
        filter(!is.na(.data[[rank_col]]), .data[[rank_col]] != "") %>%
        group_by(taxon = .data[[rank_col]], gene) %>%
        summarise(n_bins          = n(),
                  n_carrier_bins  = sum(present),
                  carriage        = mean(present),
                  .groups = "drop") %>%
        mutate(rank         = rank_col,
               classifiable = n_bins >= min_taxon_bins,
               carrier      = if_else(classifiable, carriage >= min_carriage, NA),
               housekeeping = gene %in% housekeeping_genes)
}

carriers_species <- build_catalogue(df_long, "species")

# Carry the higher ranks through so consumers can roll a species up to its
# genus/family/phylum without re-reading bin_annotation_merged.csv.
species_lineage <- bin_hq %>%
    filter(!is.na(species), species != "") %>%
    distinct(taxon = species, genus, family, phylum)

carriers_species <- carriers_species %>%
    left_join(species_lineage, by = "taxon") %>%
    arrange(taxon, gene)

write.csv2(carriers_species, file.path(out_dir, "saltgene_carriers_species.csv"),
           row.names = FALSE)
cat("\nSaved saltgene_carriers_species.csv — one row per species x gene: bin counts, carriage fraction, carrier call (NA below the bin floor), lineage\n")

n_species       <- n_distinct(carriers_species$taxon)
n_classifiable  <- n_distinct(carriers_species$taxon[carriers_species$classifiable])
bins_classified <- carriers_species %>% filter(classifiable, gene == first(gene)) %>% pull(n_bins) %>% sum()
bins_all        <- carriers_species %>% filter(gene == first(gene)) %>% pull(n_bins) %>% sum()

cat(sprintf("\nSpecies with a GTDB-Tk call: %d | classifiable (>=%d HQ bins): %d (%.1f%%)\n",
            n_species, min_taxon_bins, n_classifiable, 100 * n_classifiable / n_species))
cat(sprintf("HQ bins covered by classifiable species: %d / %d (%.1f%%) — the floor removes species, not bins\n",
            bins_classified, bins_all, 100 * bins_classified / bins_all))
cat(sprintf("Carrier calls (species x gene, housekeeping excluded): %d across %d species\n",
            sum(carriers_species$carrier & !carriers_species$housekeeping, na.rm = TRUE),
            n_distinct(carriers_species$taxon[carriers_species$carrier &
                                              !carriers_species$housekeeping])))

coverage_by_floor <- map_dfr(c(1, 2, 3, 5, 10), function(k) {
    per_species <- carriers_species %>% filter(gene == first(gene))
    tibble(floor_bins   = k,
           n_species    = sum(per_species$n_bins >= k),
           pct_species  = 100 * mean(per_species$n_bins >= k),
           n_bins       = sum(per_species$n_bins[per_species$n_bins >= k]),
           pct_bins     = 100 * sum(per_species$n_bins[per_species$n_bins >= k]) / sum(per_species$n_bins))
})
write.csv2(coverage_by_floor, file.path(out_dir, "carrier_catalogue_floor_coverage.csv"),
           row.names = FALSE)
cat("\nCoverage by candidate bin floor:\n")
print(as.data.frame(coverage_by_floor), digits = 3)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: SENSITIVITY OF THE CALL TO THE BIN FLOOR AND THE 50% RULE
# ══════════════════════════════════════════════════════════════════════════════

# At exactly 2 bins, ">=50%" means one carrying bin is enough — the single
# annotation the floor was meant to guard against. This section reports how
# often that boundary case actually arises, and how many carrier calls a
# strict >50% rule would flip, so the rule is a documented choice.
boundary <- carriers_species %>%
    filter(!housekeeping) %>%
    mutate(bin_class = case_when(n_bins == 1 ~ "1 bin",
                                 n_bins == 2 ~ "2 bins",
                                 n_bins <= 4 ~ "3-4 bins",
                                 TRUE        ~ ">=5 bins"),
           bin_class = factor(bin_class, levels = c("1 bin", "2 bins", "3-4 bins", ">=5 bins"))) %>%
    group_by(bin_class) %>%
    summarise(species_gene_pairs    = n(),
              pct_carriage_zero     = 100 * mean(carriage == 0),
              pct_carriage_half     = 100 * mean(abs(carriage - 0.5) < 1e-9),
              pct_carriage_one      = 100 * mean(carriage == 1),
              pct_carrier_ge50      = 100 * mean(carriage >= 0.5),
              pct_carrier_gt50      = 100 * mean(carriage > 0.5),
              .groups = "drop")

write.csv2(boundary, file.path(out_dir, "carrier_catalogue_rule_sensitivity.csv"),
           row.names = FALSE)
cat("\nCarriage distribution by bin count (how decisive is the 50% rule?):\n")
print(as.data.frame(boundary), digits = 3)

rule_flip <- carriers_species %>%
    filter(!housekeeping, classifiable) %>%
    summarise(calls_ge50 = sum(carriage >= min_carriage),
              calls_gt50 = sum(carriage > min_carriage)) %>%
    mutate(n_flipped = calls_ge50 - calls_gt50,
           pct_flipped = 100 * n_flipped / calls_ge50)
cat(sprintf("\nCarrier calls under >=50%%: %d | under strict >50%%: %d | flipped: %d (%.1f%%)\n",
            rule_flip$calls_ge50, rule_flip$calls_gt50,
            rule_flip$n_flipped, rule_flip$pct_flipped))

p_carriage <- carriers_species %>%
    filter(!housekeeping) %>%
    mutate(bin_class = case_when(n_bins == 1 ~ "1 bin",
                                 n_bins == 2 ~ "2 bins",
                                 n_bins <= 4 ~ "3-4 bins",
                                 TRUE        ~ ">=5 bins"),
           bin_class = factor(bin_class, levels = c("1 bin", "2 bins", "3-4 bins", ">=5 bins"))) %>%
    ggplot(aes(x = carriage)) +
    geom_histogram(binwidth = 0.05, fill = "#08306B", colour = NA) +
    geom_vline(xintercept = min_carriage, linetype = "dashed", colour = "firebrick") +
    facet_wrap(~ bin_class, scales = "free_y", nrow = 1) +
    scale_y_continuous(labels = scales::comma) +
    labs(x = "Fraction of a species' HQ bins carrying the gene",
         y = "Species x gene pairs",
         title = "Carriage fraction by number of HQ bins per species",
         subtitle = sprintf("dashed line = the >=%.0f%% carrier rule; housekeeping genes excluded",
                            100 * min_carriage)) +
    theme_Publication()

ggsave(file.path(out_dir, "carrier_catalogue_carriage_distribution.pdf"), p_carriage,
       width = 11, height = 4)
cat("Saved: carrier_catalogue_carriage_distribution.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: GENUS-LEVEL CATALOGUE (FALLBACK)
# ══════════════════════════════════════════════════════════════════════════════

# The species catalogue is keyed on GTDB-Tk species names, while the exposure
# it will be joined to is MetaPhlAn species abundance. Those two namespaces do
# not agree completely, so a genus-level catalogue is kept as the fallback for
# species that fail to match — coarser (it blurs within-genus differences in
# gene content) but far more robust to naming mismatches.
carriers_genus <- build_catalogue(df_long, "genus") %>%
    left_join(bin_hq %>% filter(!is.na(genus), genus != "") %>%
                  distinct(taxon = genus, family, phylum),
              by = "taxon") %>%
    arrange(taxon, gene)

write.csv2(carriers_genus, file.path(out_dir, "saltgene_carriers_genus.csv"),
           row.names = FALSE)
cat("\nSaved saltgene_carriers_genus.csv — same columns at genus rank\n")

n_genus      <- n_distinct(carriers_genus$taxon)
n_genus_clas <- n_distinct(carriers_genus$taxon[carriers_genus$classifiable])
cat(sprintf("Genera with a GTDB-Tk call: %d | classifiable (>=%d HQ bins): %d (%.1f%%)\n",
            n_genus, min_taxon_bins, n_genus_clas, 100 * n_genus_clas / n_genus))
cat(sprintf("Carrier calls (genus x gene, housekeeping excluded): %d across %d genera\n",
            sum(carriers_genus$carrier & !carriers_genus$housekeeping, na.rm = TRUE),
            n_distinct(carriers_genus$taxon[carriers_genus$carrier &
                                            !carriers_genus$housekeeping])))
