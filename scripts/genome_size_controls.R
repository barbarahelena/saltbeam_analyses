# Genome-size and assembly-quality controls
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# WHY THIS FILE EXISTS
# Until now the negative control in this project was galE, on the reading that
# it is housekeeping and so cannot respond to salt. That reading is wrong:
# galE, murB and mazG are in the panel precisely because the galE/murB/mazG
# combination is reported to induce osmoadaptation. A gene put in the panel for
# its osmoadaptation role cannot also be the control that proves the panel's
# signal is not osmoadaptation. Every result that leaned on galE as a control
# has to be re-read, and nothing in this project treats those three as
# housekeeping any more.
#
# WHAT REPLACES IT
# The thing a negative control was meant to catch is a gene abundance that
# moves for reasons having nothing to do with the gene. In shotgun read data
# the biggest such reason is how big the genomes in the sample are: a family's
# RPM is copies per cell divided by reads per cell, so a community of larger
# genomes dilutes every single-copy family at once. That is measurable here,
# and it is a quantity rather than a proxy gene.
#
#   community_genome_size()  per sample, the abundance-weighted average genome
#                            size of the community (AGS), built from MetaPhlAn
#                            abundances and the genome sizes of this cohort's
#                            own HQ bins
#   assembly_quality()       per participant, the bins recovered for them: how
#                            many, how complete, how large
#
# GENOME SIZES ARE COMPLETENESS-CORRECTED. A bin at 92% completeness is missing
# 8% of its genome, so its assembled length understates the organism. Each bin
# contributes genome_size / (completeness/100), which is why the adjusted
# median (2.37 Mb) sits above the raw one (2.30 Mb).
#
# COVERAGE. A MetaPhlAn species gets a genome size from this cohort's bins at
# species rank where possible and at genus rank otherwise. That reaches about
# 56% of community abundance at the median, against 24% for species-only
# matching, and AGS is the weighted mean over the matched part. The unmatched
# part is assumed to resemble the matched part, which is the standard
# assumption for this quantity and the reason the coverage is reported per
# sample alongside it.

library(tidyverse)

source("scripts/bin_quality.R")

bin_table_path <-
    "results/1_helius/1_annotation/saltgenes_assembly_helius/bin_annotation_merged.csv"

# The three families the osmoadaptation report covers. Named so a script can
# report them as a group; they carry no special status and are panel genes.
galE_murB_mazG <- c("galE", "murB", "mazG")

# Lowercase, underscore-joined, suffix-stripped: matches a GTDB name to a
# MetaPhlAn one ("Prevotella_A copri" and "Prevotella_copri" both -> prevotella_copri).
gs_norm <- function(x) {
    str_to_lower(str_replace_all(
        str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "), "[ _]+", "_"))
}

read_bins_for_size <- function(tier = bin_quality_tier(), path = bin_table_path) {
    if (!file.exists(path)) {
        stop(sprintf(paste("No bin table at %s — run",
                           "scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R"), path))
    }
    read.csv2(path, stringsAsFactors = FALSE) %>%
        filter_bin_quality(tier, quiet = TRUE) %>%
        mutate(genome_size = as.numeric(genome_size),
               completeness = as.numeric(completeness),
               contamination = as.numeric(contamination),
               # completeness-corrected size: what the whole genome would be
               gs_adj = genome_size / (completeness / 100))
}

# ── Per-sample community average genome size ──────────────────────────────────
community_genome_size <- function(tier = bin_quality_tier(), quiet = FALSE) {
    bins <- read_bins_for_size(tier) %>% filter(!is.na(gs_adj))

    sp_gs <- bins %>% group_by(k = gs_norm(species)) %>%
        summarise(gs = median(gs_adj), .groups = "drop")
    ge_gs <- bins %>% group_by(k = gs_norm(genus)) %>%
        summarise(gs = median(gs_adj), .groups = "drop")

    ab <- as.matrix(readRDS("data/HELIUS/shotgun_abundance.RDS"))
    tt <- readRDS("data/HELIUS/shotgun_taxtable.RDS")

    mp <- tibble(mp_species = colnames(ab)) %>%
        left_join(tt %>% transmute(mp_species = Species, mp_genus = Genus),
                  by = "mp_species") %>%
        mutate(ks = gs_norm(mp_species), kg = gs_norm(mp_genus)) %>%
        left_join(sp_gs %>% transmute(ks = k, gs_sp = gs), by = "ks") %>%
        left_join(ge_gs %>% transmute(kg = k, gs_ge = gs), by = "kg") %>%
        mutate(gs = coalesce(gs_sp, gs_ge))

    has <- !is.na(mp$gs)
    w   <- ab[, has, drop = FALSE]
    wsum <- rowSums(w, na.rm = TRUE)
    ags <- as.numeric(w %*% mp$gs[has]) / wsum
    ags[wsum <= 0] <- NA_real_

    out <- tibble(sampleID = rownames(ab),
                  ags = ags,
                  ags_coverage = wsum / rowSums(ab, na.rm = TRUE)) %>%
        mutate(log_ags = log10(ags))

    if (!quiet) {
        cat(sprintf(paste0("Community genome size (%s bins): %d of %d MetaPhlAn species sized; ",
                           "median AGS %.2f Mb (IQR %.2f-%.2f), median coverage %.0f%%\n"),
                    tier, sum(has), nrow(mp),
                    median(out$ags, na.rm = TRUE) / 1e6,
                    quantile(out$ags, 0.25, na.rm = TRUE) / 1e6,
                    quantile(out$ags, 0.75, na.rm = TRUE) / 1e6,
                    100 * median(out$ags_coverage, na.rm = TRUE)))
    }
    out
}

# ── Per-participant assembly quality ──────────────────────────────────────────
# The bin table keys participants without the leading S the clinical table
# uses, so the prefix is added here and nowhere else.
assembly_quality <- function(tier = bin_quality_tier(), quiet = FALSE) {
    out <- read_bins_for_size(tier) %>%
        filter(nzchar(participant_id)) %>%
        group_by(ID = paste0("S", participant_id)) %>%
        summarise(n_bins_hq        = n(),
                  mean_completeness = mean(completeness, na.rm = TRUE),
                  mean_genome_size  = mean(genome_size, na.rm = TRUE),
                  mean_contamination = mean(contamination, na.rm = TRUE),
                  .groups = "drop")
    if (!quiet) {
        cat(sprintf(paste0("Assembly quality (%s): %d participants; median %d bins, ",
                           "completeness %.1f%%, genome size %.2f Mb\n"),
                    tier, nrow(out), median(out$n_bins_hq),
                    median(out$mean_completeness),
                    median(out$mean_genome_size) / 1e6))
    }
    out
}
