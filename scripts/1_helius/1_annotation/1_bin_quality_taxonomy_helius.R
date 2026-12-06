# HELIUS bin quality + taxonomy — foundation for scripts/1_helius/1_annotation/*
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# HELIUS assemblies were processed in three sequencing batches, so CheckM2
# (checkm2_summary_{1,2,3}.tsv), GTDB-Tk (gtdbtk_summary_{1,2,3}.tsv), and bin
# depth (bin_depths_summary_{1,2,3}.tsv) each come as three separate files
# that need merging into one bin-level table before they're usable.
#
# This script is the shared foundation for the rest of 2_annotation/: it
# writes bin_annotation_merged.csv, and every other script in this folder
# reads that CSV instead of re-deriving the merge itself (a deliberate
# departure from the "every script stands alone" convention used elsewhere
# in this repo — chosen here because the merge is the expensive, easy-to-
# get-wrong part, and there are 5 downstream scripts that all need it
# identically). Run this script first; the others will fail without its
# output.
#
# Bins DO trace back to participants: each co-assembly group (the "group-N"
# in a bin_id) pools reads from exactly one participant's baseline AND
# follow-up sample — confirmed on all three samplesheets (every group has
# exactly 2 samples, both from the same participant number). So a bin's
# gene/taxon content reflects that participant across both visits combined,
# not one visit specifically — there's no way to attribute a bin to just
# baseline or just follow-up. The group/participant/sample IDs are attached
# as a join key for scripts that want to link assembly-level findings to
# clinicaldata_long.RDS; no outcome testing is done here.
#
# QC columns saved (mimag_medium, mimag_hq, depth_ok, pass_qc) are
# informational — this script does NOT decide which downstream analyses use
# which filter. Downstream scripts select a tier through
# scripts/bin_quality.R, which defaults to HQ; only
# 5_species_richness_extremes_helius.R additionally applies the depth filter
# (depth_ok), scoped to that one analysis.
#
# Section 1: Load & merge CheckM2 + GTDB-Tk + bin depth across the three
#            assembly batches; attach co-assembly group -> participant/sample
# Section 2: Bin quality overview (completeness/contamination, MIMAG filter;
#            depth reported but not folded into the shared bin_hq)
# Section 3: Taxonomic composition (classified, bins at the active quality tier)

library(tidyverse)
library(ggthemes)
library(ggsci)


source("scripts/bin_quality.R")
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

# Two MIMAG tiers, both written out, so downstream scripts declare which bar
# they stand on instead of inheriting one from a misleading name. Until now a
# single flag called `mimag_hq` held the MEDIUM thresholds (>=50 / <10), which
# the stdout line below correctly described as medium-quality — code and output
# disagreeing is how a methods section ends up claiming high-quality bins it
# never used.
#
# HQ is the primary bar now. The reason is completeness, not contamination:
# filtering to >90% raises prevalence across the panel (mscL +9.2, mazG +7.8,
# galE +7.0 points) because less-complete bins lack genes they actually carry,
# and that deflation is uneven across families — strongest in the mid-prevalence
# range, negligible for the near-universal and the rare. The medium set
# therefore distorts exactly the between-family comparison the analysis makes.
# Contamination turns out not to drive false presence here: tightening it
# produces no drop above 0.9 points for any family.
#
# Medium stays available as the reported sensitivity tier (see
# scripts/bin_quality.R), because the HQ set loses 1214 -> 720 species and the
# bins it drops are not random: they skew to lower-abundance, uncultured
# lineages, so taxonomic-breadth questions are better served by medium.
min_completeness_medium  <- 50
max_contamination_medium <- 10
min_completeness_hq      <- 90
max_contamination_hq     <- 5

# Very low bar — just enough to require SOME measured coverage support for
# the bin, not a real coverage-adequacy threshold. bin_depths_summary_*.tsv
# gives each bin's depth in its own two originating samples (baseline +
# follow-up of the same co-assembly group; see Section 1); ~13% of those
# per-sample values are exactly 0 (the bin wasn't recovered from reads in
# that one sample), so summing the two and requiring >=1 flags bins with
# essentially no read support in EITHER sample. Reported here, but NOT
# applied to the shared bin_hq — see header.
min_bin_depth <- 1

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: LOAD & MERGE CHECKM2 + GTDB-TK + DEPTH ACROSS THE THREE BATCHES
# ══════════════════════════════════════════════════════════════════════════════

checkm_paths <- sprintf("data/HELIUS/checkm2_summary_%d.tsv", 1:3)
gtdbtk_paths <- sprintf("data/HELIUS/gtdbtk_summary_%d.tsv", 1:3)
depth_paths  <- sprintf("data/HELIUS/bin_depths_summary_%d.tsv", 1:3)

quality <- map_dfr(seq_along(checkm_paths), function(i) {
    read_tsv(checkm_paths[i], show_col_types = FALSE) %>%
        transmute(bin_id = Name, batch = i,
                  completeness = Completeness, contamination = Contamination,
                  genome_size = Genome_Size, gc_content = GC_Content,
                  n_contigs = Total_Contigs)
})

# Bin IDs are unique across batches (checked on the raw files: 0 duplicates) —
# batches are disjoint assembly runs, not resampling of the same bins.
n_dup_bins <- sum(duplicated(quality$bin_id))
if (n_dup_bins > 0) warning(sprintf("%d bin_id(s) duplicated across CheckM2 batches — check batch files", n_dup_bins))

tax_ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")

taxonomy <- map_dfr(seq_along(gtdbtk_paths), function(i) {
    read_tsv(gtdbtk_paths[i], show_col_types = FALSE) %>%
        transmute(bin_id = str_remove(user_genome, "\\.fa$"), classification) %>%
        separate(classification, into = tax_ranks, sep = ";", fill = "right", remove = TRUE) %>%
        mutate(across(all_of(tax_ranks), ~ na_if(str_remove(.x, "^[a-z]__"), "")))
})

bin_annotation <- quality %>% left_join(taxonomy, by = "bin_id")

# ── Bin depth (3 batches) — same batch structure as CheckM2/GTDB-Tk ───────────
# bin x sample matrix, mostly blank; exactly 2 non-missing values per bin
# (checked: every bin with any data has exactly 2), matching that bin's own
# co-assembly group samples (baseline + follow-up). Summed into one
# total-depth-per-bin figure.
#
# col_types is NOT optional here: readr guesses each column's type from a
# sample of early rows, and columns that happen to show only "0"/blank early
# get guessed as logical — then real decimal depths later in that same
# column silently become NA instead of erroring (110 columns affected across
# the 3 batches, confirmed via problems()). Forcing every sample column to
# double avoids that data loss.
bin_depth <- map_dfr(depth_paths, function(p) {
    read_tsv(p, show_col_types = FALSE,
             col_types = cols(bin = col_character(), .default = col_double())) %>%
        pivot_longer(-bin, names_to = "sample_id", values_to = "depth") %>%
        transmute(bin_id = str_remove(bin, "\\.fa$"), sample_id, depth) %>%
        filter(!is.na(depth))
}) %>%
    group_by(bin_id) %>%
    summarise(bin_depth_total = sum(depth), n_depth_samples = n(), .groups = "drop")

bin_annotation <- bin_annotation %>% left_join(bin_depth, by = "bin_id")

# ── Co-assembly group -> participant/sample linkage (samplesheets, 3 batches) ──
# group numbers are unique across all three samplesheets (checked: no overlap
# between batches), so joining on group alone (without batch) is safe.
samplesheet_paths <- sprintf("data/HELIUS/samplesheet_%d.csv", 1:3)

group_links <- map_dfr(samplesheet_paths, read_csv, show_col_types = FALSE) %>%
    mutate(timepoint      = if_else(str_starts(sample, "HELIBA"), "baseline", "followup"),
           participant_id = str_extract(sample, "[0-9]+$"))

group_links_wide <- group_links %>%
    select(group, timepoint, sample) %>%
    pivot_wider(names_from = timepoint, values_from = sample, names_prefix = "sample_") %>%
    left_join(group_links %>% distinct(group, participant_id), by = "group")

bin_annotation <- bin_annotation %>%
    mutate(group_id = as.integer(str_extract(bin_id, "(?<=-group-)[0-9]+"))) %>%
    left_join(group_links_wide, by = c("group_id" = "group"))

n_linked <- sum(!is.na(bin_annotation$participant_id))
cat(sprintf("Bins linked to a participant via co-assembly group: %d / %d (%.1f%%)\n",
            n_linked, nrow(bin_annotation), 100 * n_linked / nrow(bin_annotation)))

n_classified <- sum(!is.na(bin_annotation$genus) | !is.na(bin_annotation$phylum))
cat(sprintf("Assembled bins: %d across 3 batches (batch 1: %d | batch 2: %d | batch 3: %d)\n",
            nrow(bin_annotation), sum(quality$batch == 1), sum(quality$batch == 2), sum(quality$batch == 3)))
cat(sprintf("Classified (GTDB-Tk, domain or genus assigned): %d / %d (%.1f%%)\n",
            n_classified, nrow(bin_annotation), 100 * n_classified / nrow(bin_annotation)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: BIN QUALITY OVERVIEW
# ══════════════════════════════════════════════════════════════════════════════

bin_annotation <- bin_annotation %>%
    mutate(mimag_medium = completeness >= min_completeness_medium &
                          contamination <  max_contamination_medium,
           mimag_hq     = completeness >  min_completeness_hq &
                          contamination <  max_contamination_hq,
           depth_ok     = coalesce(bin_depth_total, 0) >= min_bin_depth,
           pass_qc      = mimag_hq & depth_ok)

n_medium <- sum(bin_annotation$mimag_medium)
n_hq <- sum(bin_annotation$mimag_hq)
n_depth_ok <- sum(bin_annotation$depth_ok)
n_pass_qc <- sum(bin_annotation$pass_qc)
cat(sprintf("\nMIMAG medium-quality bins (>=%d%% complete, <%d%% contamination): %d / %d (%.1f%%)\n",
            min_completeness_medium, max_contamination_medium, n_medium,
            nrow(bin_annotation), 100 * n_medium / nrow(bin_annotation)))
cat(sprintf("MIMAG HIGH-quality bins (>%d%% complete, <%d%% contamination): %d / %d (%.1f%%)  <- primary bar\n",
            min_completeness_hq, max_contamination_hq, n_hq,
            nrow(bin_annotation), 100 * n_hq / nrow(bin_annotation)))
cat(sprintf("Depth-filtered bins (>=%.0fx summed depth across the bin's own 2 samples): %d / %d (%.1f%%)\n",
            min_bin_depth, n_depth_ok, nrow(bin_annotation), 100 * n_depth_ok / nrow(bin_annotation)))
cat(sprintf("Pass BOTH (informational only — see header for which scripts use which filter): %d / %d (%.1f%%)\n",
            n_pass_qc, nrow(bin_annotation), 100 * n_pass_qc / nrow(bin_annotation)))

write.csv2(bin_annotation, file.path(out_dir, "bin_annotation_merged.csv"), row.names = FALSE)
cat("Saved bin_annotation_merged.csv — one row per bin: batch, CheckM2 quality, depth, QC flags, GTDB-Tk taxonomy, participant linkage\n")

quality_by_batch <- bin_annotation %>%
    group_by(batch) %>%
    summarise(n_bins = n(), n_mimag_hq = sum(mimag_hq),
              pct_mimag_hq = n_mimag_hq / n_bins,
              median_completeness = median(completeness), median_contamination = median(contamination),
              .groups = "drop")

write.csv2(quality_by_batch, file.path(out_dir, "quality_by_batch.csv"), row.names = FALSE)
cat("Saved quality_by_batch.csv\n")

# Both tiers on one panel: the HQ bar is what analyses stand on, and the band
# between the two sets of guides is what raising the bar discards.
p_quality <- bin_annotation %>%
    mutate(batch = factor(batch),
           tier = factor(case_when(mimag_hq     ~ "MIMAG high",
                                   mimag_medium ~ "Medium only",
                                   TRUE         ~ "Fails both"),
                         levels = c("MIMAG high", "Medium only", "Fails both"))) %>%
    ggplot(aes(x = completeness, y = contamination, colour = tier)) +
    geom_hline(yintercept = max_contamination_medium, linetype = "dotted", colour = "grey65") +
    geom_vline(xintercept = min_completeness_medium,  linetype = "dotted", colour = "grey65") +
    geom_hline(yintercept = max_contamination_hq, linetype = "dashed", colour = "grey35") +
    geom_vline(xintercept = min_completeness_hq,  linetype = "dashed", colour = "grey35") +
    geom_point(size = 0.7, alpha = 0.4) +
    facet_wrap(~ batch, labeller = labeller(batch = ~ paste("Batch", .))) +
    scale_colour_manual(values = c(`MIMAG high`  = "#08306B",
                                   `Medium only` = "#F0824A",
                                   `Fails both`  = "#BDBDBD"),
                        name = "Quality tier", drop = FALSE) +
    labs(x = "Completeness (%)", y = "Contamination (%)",
         title = "Bin quality by assembly batch",
         subtitle = sprintf(paste0("Dashed = MIMAG high (>%d%% complete, <%d%% contamination): %d / %d bins. ",
                                   "Dotted = medium (>=%d%%, <%d%%): %d / %d."),
                            min_completeness_hq, max_contamination_hq, n_hq, nrow(bin_annotation),
                            min_completeness_medium, max_contamination_medium, n_medium, nrow(bin_annotation))) +
    theme_Publication()

ggsave(file.path(out_dir, "quality_by_batch.pdf"), p_quality, width = 11, height = 4.5, device = cairo_pdf)
cat("Saved: quality_by_batch.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: TAXONOMIC COMPOSITION (bins at the active quality tier)
# ══════════════════════════════════════════════════════════════════════════════

bin_hq <- bin_annotation %>% filter_bin_quality()

phylum_counts <- bin_hq %>%
    mutate(phylum = coalesce(phylum, "Unclassified")) %>%
    count(phylum, name = "n_bins") %>%
    arrange(desc(n_bins))

write.csv2(phylum_counts, file.path(out_dir, "phylum_composition.csv"), row.names = FALSE)
cat(sprintf("\nSaved phylum_composition.csv — %d phyla among %d bins at the active quality tier\n",
            nrow(phylum_counts), nrow(bin_hq)))

top_phyla <- phylum_counts %>% filter(phylum != "Unclassified") %>% slice_max(n_bins, n = 15) %>% pull(phylum)

p_phylum <- phylum_counts %>%
    mutate(phylum = if_else(phylum %in% c(top_phyla, "Unclassified"), phylum, "Other")) %>%
    group_by(phylum) %>% summarise(n_bins = sum(n_bins), .groups = "drop") %>%
    mutate(phylum = fct_reorder(phylum, n_bins)) %>%
    ggplot(aes(x = phylum, y = n_bins)) +
    geom_col(fill = "#1F77B4FF", width = 0.7, alpha = 0.85) +
    coord_flip() +
    labs(x = "", y = "Bins (n)",
         title = "Taxonomic composition of assembled bins",
         subtitle = sprintf("bins at the active quality tier, top 15 phyla (n = %d)", nrow(bin_hq))) +
    theme_Publication()

ggsave(file.path(out_dir, "phylum_composition.pdf"), p_phylum, width = 8, height = 6, device = cairo_pdf)
cat("Saved: phylum_composition.pdf\n")

message("\nDone. bin_annotation_merged.csv written to ", out_dir, "/")
message("Continue with scripts/1_helius/1_annotation/2_gene_prevalence_cooccurrence_helius.R.")
