# HELIUS — WITHIN-SPECIES osmoadaptation gene presence vs blood pressure
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# 16_targeted_species_pairs_bp.R compares DIFFERENT species to each other
# (e.g. Desulfovibrio piger vs. another Desulfovibrio species). That
# contrast is confounded by everything that differs between species —
# phylogeny, genome size, niche, co-occurring taxa — any of which can drive
# a BP association on its own, with the gene content along for the ride.
#
# This script instead stays WITHIN one species: every HQ bin assigned to a
# given species comes from one participant (co-assembly group = one
# participant's baseline + follow-up pooled, see
# 1_bin_quality_taxonomy_helius.R), and bins of the same species differ in
# which osmoadaptation genes they carry. If a gene itself matters for BP,
# participants whose strain carries it should differ in BP from
# participants whose strain doesn't — within the same species, which holds
# phylogeny, genome size class and niche fixed by construction. Which bin a
# participant carries is not randomised, so this is still observational,
# just with fewer taxonomic confounders than a between-species comparison.
#
# EXPOSURE: PER-GENE PRESENCE/ABSENCE, NOT A SUMMED SCORE. Each of the 29
# core osmoadaptation genes (gene_panel.R) is tested as its own yes/no
# contrast within a species: "does this species' BP differ between bins
# that carry gene X and bins that don't" — not "does BP track how many
# genes a bin carries". Regressing on a gene count assumes the genes act
# additively and interchangeably, and collapses mechanistically different
# genes (a betaine transporter vs. a Na+/H+ antiporter subunit) into one
# number; a per-gene presence contrast makes no such assumption, at the
# cost of a separate, usually smaller-n test for every gene.
#
# ONE BIN PER PARTICIPANT PER SPECIES (not guaranteed in general, checked
# here): a participant contributes at most one HQ bin for a given species in
# this cohort, so "within species" and "within participant" coincide and no
# collapsing rule is needed.
#
# Tested for the 3 pairs from the user's request, AS SINGLE SPECIES (one
# set of per-gene models per species, not per pair — the pairing was for the
# between-species comparison; within one species there is nothing to pair):
#   Desulfovibrio piger, Desulfovibrio sp900556755
#   Lactobacillus delbrueckii, Limosilactobacillus mucosae/fermentum/reuteri,
#     Levilactobacillus brevis, Lacticaseibacillus paracasei/rhamnosus
#   Prevotella lascolaii, Paraprevotella xylaniphila, Phocaeicola vulgatus,
#     Prevotella intestinigallinarum, Paraprevotella clara, Phocaeicola coprocola
#
# plus, as a FULL extension of the same design beyond the 3 requested pairs,
# every OTHER species in the assembly with enough HQ bins and at least one
# gene with both a carrier and a non-carrier group clearing min_group_n
# (sections 4-5). This is not just a power check any more: it is reported as
# its own result set (with FDR across the fitted models), so a species
# outside the 3 requested pairs that shows a real within-species contrast is
# visible, not just used as a null-rate denominator for the requested ones.
#
# POWER IS THE LIMITING FACTOR, REPORTED EXPLICITLY. A gene is tested in a
# species only if BOTH the carrier and non-carrier group clear a minimum
# size (min_group_n) — most (species, gene) combinations here fail that,
# because the requested species have very few HQ bins to begin with (as few
# as 1) and many genes are fixed (100% or 0% carriage) within a species.
# Every result row reports n, how many bins carry the gene, and
# skipped_reason when a gene could not be tested, so this is visible rather
# than silently dropped.
#
# Model: lm(outcome ~ gene_present + Age + Sex), one row per bin's
# participant; HT_BPMed via glm(family = binomial). gene_present is a factor
# (TRUE/FALSE), so the model is an age/sex-adjusted group comparison, i.e.
# the regression equivalent of a t-test between carriers and non-carriers.
#
# Section 1: Per-bin gene presence/absence (core panel), joined to BP
# Section 2: Requested species — per-gene yes/no model fits
# Section 3: Requested species — plots
# Section 4: All other eligible species — same design, every gene
# Section 5: All other eligible species — plots, one per gene

library(tidyverse)
library(ggthemes)
library(ggsci)

source("scripts/bin_quality.R")
source("scripts/helius_cohort.R")
source(file.path("scripts", "1_helius", "3_osmorich", "gene_panel.R"))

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

assembly_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
out_dir <- cohort_out("results/1_helius/3_osmorich/within_species_gene_presence_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars        <- c("Age", "Sex")
outcomes_lm   <- c("SBP", "DBP", "MAP")
outcomes_bin  <- c("HT_BPMed")
min_group_n   <- 5   # floor PER GROUP (carriers and non-carriers each) to attempt a fit

requested_species <- c(
    "Desulfovibrio piger", "Desulfovibrio sp900556755",
    "Lactobacillus delbrueckii", "Limosilactobacillus mucosae",
    "Limosilactobacillus fermentum", "Limosilactobacillus reuteri",
    "Levilactobacillus brevis", "Lacticaseibacillus paracasei",
    "Lacticaseibacillus rhamnosus",
    "Prevotella lascolaii", "Paraprevotella xylaniphila", "Phocaeicola vulgatus",
    "Prevotella intestinigallinarum", "Paraprevotella clara", "Phocaeicola coprocola"
)
requested_groups <- tribble(
    ~species,                           ~group_pair,       ~side,
    "Desulfovibrio piger",              "Desulfovibrio",   "A",
    "Desulfovibrio sp900556755",        "Desulfovibrio",   "B",
    "Lactobacillus delbrueckii",        "Lactobacillus",   "A",
    "Limosilactobacillus mucosae",      "Lactobacillus",   "B",
    "Limosilactobacillus fermentum",    "Lactobacillus",   "B",
    "Limosilactobacillus reuteri",      "Lactobacillus",   "B",
    "Levilactobacillus brevis",         "Lactobacillus",   "B",
    "Lacticaseibacillus paracasei",     "Lactobacillus",   "B",
    "Lacticaseibacillus rhamnosus",     "Lactobacillus",   "B",
    "Prevotella lascolaii",             "Prevotella_trio", "A",
    "Paraprevotella xylaniphila",       "Prevotella_trio", "A",
    "Phocaeicola vulgatus",             "Prevotella_trio", "A",
    "Prevotella intestinigallinarum",   "Prevotella_trio", "B",
    "Paraprevotella clara",             "Prevotella_trio", "B",
    "Phocaeicola coprocola",            "Prevotella_trio", "B"
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PER-BIN GENE PRESENCE/ABSENCE, JOINED TO BP
# ══════════════════════════════════════════════════════════════════════════════

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq)) %>%
    filter_bin_quality()

genes_wide <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE)
cg <- core_genes(unique(genes_wide$gene))
cat(sprintf("Core osmoadaptation gene panel: %d genes (%s)\n",
            length(cg), paste(cg, collapse = ", ")))

# One row per (bin, gene): TRUE/FALSE presence, not a count. This is the
# table every per-gene model below subsets by `gene == g`.
gene_presence <- genes_wide %>%
    filter(gene %in% cg) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    transmute(bin_id, gene, present = value > 0)

bin_meta <- bin_ann %>%
    select(bin_id, species, participant_id, sample_baseline,
          completeness, contamination, genome_size) %>%
    filter(!is.na(species), species != "", !is.na(sample_baseline))

# Confirm the one-bin-per-participant-per-species assumption instead of
# assuming it. Keyed on sample_baseline, not participant_id: the bin
# table's participant_id is the bare HELIUS number, while the clinical
# table's join key is sampleID (HELIBA_/HELIFU_-prefixed), so
# sample_baseline (already a HELIBA_ id, attached in Section 1 of the
# annotation script) is the key that actually matches helius_clinical()'s
# sampleID at the baseline visit.
dup_check <- bin_meta %>% count(species, sample_baseline) %>% filter(n > 1)
if (nrow(dup_check) > 0) {
    cat(sprintf("\n%d (species, participant) pairs have >1 HQ bin — keeping the first bin per pair:\n",
                nrow(dup_check)))
    print(as.data.frame(dup_check %>% count(species, name = "n_affected_participants")))
    bin_meta <- bin_meta %>%
        group_by(species, sample_baseline) %>%
        slice(1) %>%
        ungroup()
} else {
    cat("\nConfirmed: at most one HQ bin per participant per species — no collapsing needed.\n")
}

clin_bl <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

bin_meta_clin <- bin_meta %>%
    inner_join(clin_bl, by = c("sample_baseline" = "sampleID"))

cat(sprintf("Bins with a baseline participant match: %d\n", nrow(bin_meta_clin)))

# ── Per (species, gene) carriage summary — the power/variance check ──────────
species_gene_summary <- gene_presence %>%
    inner_join(bin_meta_clin %>% select(bin_id, species), by = "bin_id") %>%
    group_by(species, gene) %>%
    summarise(n_bins = n(), n_carrier = sum(present), n_noncarrier = sum(!present),
              .groups = "drop") %>%
    arrange(species, gene)
write.csv2(species_gene_summary, file.path(out_dir, "species_gene_carriage_summary.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: REQUESTED SPECIES — PER-GENE YES/NO MODEL FITS
# ══════════════════════════════════════════════════════════════════════════════

# One model per (species, gene, outcome): outcome ~ gene_present + Age + Sex.
# gene_present is logical, so this is an age/sex-adjusted carrier vs.
# non-carrier comparison for that one gene, inside that one species.
fit_species_gene <- function(sp, g) {
    present_bins <- gene_presence %>% filter(gene == g, present) %>% pull(bin_id)
    d <- bin_meta_clin %>% filter(species == sp) %>%
        mutate(gene_present = bin_id %in% present_bins)

    n_carrier <- sum(d$gene_present)
    n_noncarrier <- sum(!d$gene_present)
    summary_row <- tibble(species = sp, gene = g, n_bins = nrow(d),
                          n_carrier = n_carrier, n_noncarrier = n_noncarrier)

    fit_one <- function(outcome, binary) {
        dd <- d %>% filter(!is.na(.data[[outcome]]), !is.na(Age), !is.na(Sex))
        if (outcome %in% outcomes_lm) dd <- dd %>% filter(AntiHT == "No")
        n_c  <- sum(dd$gene_present)
        n_nc <- sum(!dd$gene_present)
        if (n_c < min_group_n || n_nc < min_group_n) {
            return(tibble(outcome = outcome, n = nrow(dd), n_carrier_fit = n_c,
                          n_noncarrier_fit = n_nc, estimate = NA_real_,
                          se = NA_real_, pval = NA_real_,
                          skipped_reason = "group_below_floor"))
        }
        fm <- as.formula(paste(outcome, "~ gene_present +", paste(covars, collapse = " + ")))
        mod <- try(if (binary) glm(fm, data = dd, family = binomial) else lm(fm, data = dd),
                   silent = TRUE)
        cf_row <- "gene_presentTRUE"
        if (inherits(mod, "try-error") || !cf_row %in% rownames(summary(mod)$coefficients)) {
            return(tibble(outcome = outcome, n = nrow(dd), n_carrier_fit = n_c,
                          n_noncarrier_fit = n_nc, estimate = NA_real_,
                          se = NA_real_, pval = NA_real_, skipped_reason = "model_fit_failed"))
        }
        cf <- summary(mod)$coefficients
        tibble(outcome = outcome, n = nobs(mod), n_carrier_fit = n_c, n_noncarrier_fit = n_nc,
              estimate = cf[cf_row, 1], se = cf[cf_row, 2], pval = cf[cf_row, 4],
              skipped_reason = NA_character_)
    }

    bind_rows(
        map_dfr(outcomes_lm,  ~ fit_one(.x, FALSE)),
        map_dfr(outcomes_bin, ~ fit_one(.x, TRUE))
    ) %>% mutate(species = sp, gene = g) %>%
        left_join(summary_row, by = c("species", "gene"))
}

requested_species_genes <- expand_grid(species = requested_species, gene = cg)
res_requested <- map2_dfr(requested_species_genes$species, requested_species_genes$gene,
                          fit_species_gene) %>%
    left_join(requested_groups, by = "species")

write.csv2(res_requested, file.path(out_dir, "requested_species_gene_models.csv"), row.names = FALSE)

cat("\n== Requested species: per-gene presence/absence vs BP (fitted models only) ==\n")
print(as.data.frame(res_requested %>%
    filter(!is.na(estimate)) %>%
    arrange(group_pair, side, species, gene, outcome) %>%
    select(group_pair, side, species, gene, outcome, n, n_carrier_fit, n_noncarrier_fit,
           estimate, pval)))

n_fitted <- sum(!is.na(res_requested$estimate))
n_total  <- nrow(res_requested)
cat(sprintf("\n%d / %d requested (species x gene x outcome) models actually fit (rest skipped: fewer than %d bins in the carrier or non-carrier group)\n",
            n_fitted, n_total, min_group_n))

if (n_fitted > 0) {
    res_fitted_lm <- res_requested %>% filter(!is.na(estimate), outcome %in% outcomes_lm)
    cat("\nFDR within the requested-species fitted set (BH, per outcome):\n")
    res_fitted_lm <- res_fitted_lm %>% group_by(outcome) %>%
        mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
    write.csv2(res_fitted_lm, file.path(out_dir, "requested_species_gene_models_fdr.csv"), row.names = FALSE)
    print(as.data.frame(res_fitted_lm %>% arrange(pval) %>%
        select(species, gene, outcome, n, estimate, pval, qval) %>% head(15)))
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: REQUESTED SPECIES — PLOTS
# ══════════════════════════════════════════════════════════════════════════════
# One forest plot per group_pair: every fitted (species, gene) combination as
# a row, faceted by outcome, coloured by side (A/B).

grp_cols <- c(A = "#E64B35", B = "#4DBBD5")

plot_group <- function(gp) {
    d <- res_requested %>% filter(group_pair == gp, outcome %in% outcomes_lm, !is.na(estimate))
    if (nrow(d) == 0) return(invisible(NULL))
    d <- d %>% mutate(row_lab = sprintf("%s: %s (n=%d/%d)", species, gene, n_carrier_fit, n_noncarrier_fit))
    ord <- d %>% distinct(row_lab, side, species) %>% arrange(side, species, row_lab) %>% pull(row_lab)
    d <- d %>% mutate(row_lab = factor(row_lab, levels = rev(ord)),
                      lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                      sig = if_else(pval < 0.05, "p < 0.05", "ns"))
    p <- ggplot(d, aes(x = estimate, y = row_lab, colour = side)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
        geom_point(aes(shape = sig), size = 2.2) +
        facet_wrap(~ outcome, scales = "free_x") +
        scale_colour_manual(values = grp_cols, name = "Side") +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "mmHg (or logOR for HT_BPMed), carriers vs non-carriers",
             y = NULL,
             title = sprintf("%s - within-species gene presence vs BP", gp),
             subtitle = "Each row: one gene tested within one species (n carriers/non-carriers), HQ bins only, adjusted for age + sex") +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
    ggsave(file.path(out_dir, sprintf("forest_within_species_%s.pdf", gp)), p, width = 11,
          height = max(4, 1.2 + 0.3 * n_distinct(d$row_lab)))
}

walk(unique(requested_groups$group_pair), plot_group)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: ALL OTHER ELIGIBLE SPECIES — SAME DESIGN, EVERY GENE
# ══════════════════════════════════════════════════════════════════════════════
#
# Same per-gene presence/absence model as Section 2, run on every (species,
# gene) combination in the whole HQ-bin assembly that clears the group-size
# floor — not restricted to the 3 requested pairs. This both (a) extends the
# comparison to species the user did not name, in case one of them shows the
# effect the 3 requested pairs were too small to detect, and (b) still
# serves as the power/yield context for Section 2: the FDR-adjusted q-values
# here tell you whether ANYTHING in this design clears multiple-testing
# correction, which a null result in the 15 requested species should be read
# against.

eligible_pairs <- species_gene_summary %>%
    filter(n_carrier >= min_group_n, n_noncarrier >= min_group_n) %>%
    select(species, gene)

cat(sprintf("\n(species, gene) combinations eligible for the design overall (both groups >=%d): %d\n",
            min_group_n, nrow(eligible_pairs)))

res_all <- map2_dfr(eligible_pairs$species, eligible_pairs$gene, fit_species_gene)
write.csv2(res_all, file.path(out_dir, "all_eligible_species_gene_models.csv"), row.names = FALSE)

res_all_lm <- res_all %>% filter(outcome %in% outcomes_lm, !is.na(estimate))
cat(sprintf("Models actually fit across all eligible (species, gene) x BP outcomes: %d\n", nrow(res_all_lm)))
cat(sprintf("Nominal p < 0.05: %d (%.1f%%, chance alone ~5%%)\n",
            sum(res_all_lm$pval < 0.05, na.rm = TRUE),
            100 * mean(res_all_lm$pval < 0.05, na.rm = TRUE)))

res_all_lm <- res_all_lm %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
write.csv2(res_all_lm, file.path(out_dir, "all_eligible_species_gene_bp_fdr.csv"), row.names = FALSE)

# HT_BPMed is binary; its own FDR family, reported separately rather than
# pooled with the continuous BP outcomes (different test, different null).
res_all_bin <- res_all %>% filter(outcome %in% outcomes_bin, !is.na(estimate)) %>%
    mutate(qval = p.adjust(pval, method = "BH"))
write.csv2(res_all_bin, file.path(out_dir, "all_eligible_species_gene_htbpmed_fdr.csv"), row.names = FALSE)

cat("\nTop 15 by p-value across all eligible (species, gene) combinations — continuous BP:\n")
print(as.data.frame(res_all_lm %>% arrange(pval) %>%
    select(species, gene, outcome, n, n_carrier_fit, n_noncarrier_fit, estimate, pval, qval) %>% head(15)))

cat(sprintf("\nFDR-significant (q < 0.05) among all eligible species, continuous BP: %d\n",
            sum(res_all_lm$qval < 0.05, na.rm = TRUE)))
print(as.data.frame(res_all_lm %>% filter(qval < 0.05) %>% arrange(qval) %>%
    select(species, gene, outcome, n, n_carrier_fit, n_noncarrier_fit, estimate, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: ALL OTHER ELIGIBLE SPECIES — PLOTS, ONE PER GENE
# ══════════════════════════════════════════════════════════════════════════════
# One forest plot per gene (not per requested group_pair, since these species
# were not pre-grouped into pairs): every species where that gene was tested,
# faceted by outcome. Genes with no fitted species are skipped.

plot_gene <- function(g) {
    d <- res_all %>% filter(gene == g, outcome %in% outcomes_lm, !is.na(estimate))
    if (nrow(d) == 0) return(invisible(NULL))
    d <- d %>% mutate(row_lab = sprintf("%s (n=%d/%d)", species, n_carrier_fit, n_noncarrier_fit))
    # Order rows by each row's SBP estimate (falling back to the first
    # outcome available if SBP wasn't fit), then de-duplicate to one level
    # per row_lab — row_lab already encodes species + group sizes, so the
    # same row_lab is reused across the outcome facets and must appear once
    # in `levels`, not once per outcome.
    ord_basis <- d %>% filter(outcome == "SBP")
    if (nrow(ord_basis) == 0) ord_basis <- d %>% group_by(row_lab) %>% slice(1) %>% ungroup()
    ord <- ord_basis %>% distinct(row_lab, estimate) %>% arrange(estimate) %>% pull(row_lab)
    ord <- union(ord, unique(d$row_lab))   # include any row missing from ord_basis
    d <- d %>% mutate(row_lab = factor(row_lab, levels = ord),
                      lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                      sig = if_else(pval < 0.05, "p < 0.05", "ns"))
    p <- ggplot(d, aes(x = estimate, y = row_lab)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, colour = "#4DBBD5") +
        geom_point(aes(shape = sig), size = 2.2, colour = "#4DBBD5") +
        facet_wrap(~ outcome, scales = "free_x") +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "mmHg, carriers vs non-carriers", y = NULL,
             title = sprintf("Gene: %s - within-species presence vs BP, all eligible species", g),
             subtitle = "Each row: one species where this gene is tested (n carriers/non-carriers), HQ bins only, adjusted for age + sex") +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
    ggsave(file.path(out_dir, sprintf("forest_all_species_gene_%s.pdf", g)), p, width = 11,
          height = max(4, 1.2 + 0.3 * n_distinct(d$row_lab)))
}

walk(cg, plot_gene)

cat("\nDone. Outputs in", out_dir, "\n")
cat("requested_species_gene_models.csv is the direct answer for the 15 requested\n")
cat("species; all_eligible_species_gene_models.csv / _bp_fdr.csv / _htbpmed_fdr.csv\n")
cat("extend the same per-gene presence/absence design to every other species in\n")
cat("the HQ-bin assembly with enough carriers and non-carriers of some gene, with\n")
cat("its own FDR correction. skipped_reason in the requested-species table flags\n")
cat("(species, gene) combinations where the carrier or non-carrier group was too\n")
cat("small to fit at all (common among the 15 requested species — see header).\n")
