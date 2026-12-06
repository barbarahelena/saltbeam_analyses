# HELIUS — targeted species-pair comparisons vs blood pressure
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Not a screen: this script tests three SPECIFIC contrasts flagged from the
# assembly osmoadaptation-gene annotation, where paired/related taxa show
# opposite gene-presence trends. The question here is whether that opposite
# trend shows up as an opposite ASSOCIATION WITH BP too — i.e. does the taxon
# carrying more osmoadaptation machinery associate with BP in the direction
# the gene content would predict, while its relative/counterpart does not (or
# goes the other way).
#
#   pair 1  Desulfovibrio piger          vs  another Desulfovibrio species
#           (the most prevalent alternative species in the data)
#   pair 2  Lactobacillus delbrueckii    vs  Limosilactobacillus / Levilactobacillus /
#                                             Lacticaseibacillus species (whichever
#                                             are detectable)
#   pair 3  { Prevotella lascolaii, Paraprevotella xylaniphila, Phocaeicola vulgatus }
#           vs
#           { Prevotella intestinigallinarum, Paraprevotella clara, Phocaeicola coprocola }
#           (three matched genus-pairs, each tested on its own, plus a pooled
#            group contrast)
#
# TWO DATA SOURCES, TRIED IN ORDER, PER SPECIES:
#   assembly   relative bin depth within a sample (HQ bins only, see
#              scripts/bin_quality.R), from
#              results/1_helius/1_annotation/saltgenes_assembly_helius/
#              bin_annotation_merged.csv + data/HELIUS/bin_depths_summary_*.tsv.
#              This is the layer the gene-presence trend was observed in, so
#              it is the first choice whenever a species clears a usable
#              detection floor there.
#   metaphlan  data/HELIUS/shotgun_abundance.RDS, read-based relative
#              abundance. Falls back to this per species when assembly
#              prevalence is too low to fit (binning recovers far fewer
#              genomes per sample than MetaPhlAn detects reads for).
#
# Assembly species-level prevalence for every species in all three pairs is
# well under the 10% floor used elsewhere in this folder (max ~6%, most
# ~1-2%) — assemblies are the right layer for gene CONTENT, but too sparse at
# species resolution for a well-powered BP correlation. So this script always
# computes the assembly-level numbers (reported, for traceability back to the
# gene-content layer) and always computes the MetaPhlAn numbers (the
# adequately powered comparison), and the write-up should lean on MetaPhlAn.
#
# Model: lm(outcome ~ log10(rel abundance + pseudocount) + Age + Sex), on
# BP outcomes (SBP, DBP, MAP) and HT_BPMed (binary). No FDR correction here —
# this is a small, pre-specified set of contrasts, not a taxon-wide screen.
#
# Section 1: Define the pairs, load clinical + both abundance sources
# Section 2: Per-species model fits, assembly and MetaPhlAn
# Section 3: Pair-by-pair comparison tables and forest plot

library(tidyverse)
library(ggthemes)
library(ggsci)

source("scripts/bin_quality.R")
source("scripts/helius_cohort.R")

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
out_dir <- cohort_out("results/1_helius/3_osmorich/targeted_species_pairs_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars       <- c("Age", "Sex")
outcomes_lm  <- c("SBP", "DBP", "MAP")
outcomes_bin <- c("HT_BPMed")
# No prevalence floor enforced for exclusion — these are pre-specified species,
# not a screen — but every fit reports n and prevalence so an underpowered
# result is visible rather than silently dropped.

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PAIRS, CLINICAL DATA, BOTH ABUNDANCE SOURCES
# ══════════════════════════════════════════════════════════════════════════════

# GTDB species names (assembly layer) and MetaPhlAn names (read layer, "_"
# separators) are kept side by side because the two sources use different
# nomenclature/underlying taxonomies and don't always agree 1:1.
pairs <- tribble(
    ~group_pair, ~side,  ~gtdb_species,                      ~mp_species,
    "Desulfovibrio",   "A", "Desulfovibrio piger",                 "Desulfovibrio_piger",
    "Desulfovibrio",   "A", "Desulfovibrio piger_A",               NA,
    "Desulfovibrio",   "B", "Desulfovibrio sp900556755",           NA,            # most prevalent alt. in assemblies
    "Desulfovibrio",   "B", NA,                                    "Desulfovibrio_fairfieldensis", # most prevalent alt. in MetaPhlAn
    "Lactobacillus",   "A", "Lactobacillus delbrueckii",           "Lactobacillus_delbrueckii",
    "Lactobacillus",   "B", "Limosilactobacillus mucosae",         "Limosilactobacillus_mucosae",
    "Lactobacillus",   "B", "Limosilactobacillus fermentum",       "Limosilactobacillus_fermentum",
    "Lactobacillus",   "B", "Limosilactobacillus reuteri",         "Limosilactobacillus_reuteri",
    "Lactobacillus",   "B", "Levilactobacillus brevis",            "Levilactobacillus_brevis",
    "Lactobacillus",   "B", "Lacticaseibacillus paracasei",        "Lacticaseibacillus_paracasei",
    "Lactobacillus",   "B", "Lacticaseibacillus rhamnosus",        "Lacticaseibacillus_rhamnosus",
    "Prevotella_trio", "A", "Prevotella lascolaii",                "Prevotella_lascolaii",
    "Prevotella_trio", "A", "Paraprevotella xylaniphila",          "Paraprevotella_xylaniphila",
    "Prevotella_trio", "A", "Phocaeicola vulgatus",                "Phocaeicola_vulgatus",
    "Prevotella_trio", "B", "Prevotella intestinigallinarum",      NA,            # not in MetaPhlAn taxtable
    "Prevotella_trio", "B", "Paraprevotella clara",                "Paraprevotella_clara",
    "Prevotella_trio", "B", "Phocaeicola coprocola",               "Phocaeicola_coprocola"
)

write.csv2(pairs, file.path(out_dir, "pairs_definition.csv"), row.names = FALSE)

clin <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)
cat(sprintf("Baseline clinical rows: %d\n", nrow(clin)))

# ── Assembly source: relative HQ-bin depth per species, per sample ───────────
bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>% mutate(mimag_hq = as.logical(mimag_hq))

depth <- map_dfr(1:3, function(b)
    suppressWarnings(read_tsv(sprintf("data/HELIUS/bin_depths_summary_%d.tsv", b),
                              show_col_types = FALSE))) %>%
    { suppressWarnings(.) } %>%
    pivot_longer(-bin, names_to = "sampleID", values_to = "depth") %>%
    filter(!is.na(depth)) %>%
    mutate(bin_id = str_remove(bin, "[.]fa$")) %>%
    filter(!str_detect(bin, "Unbinned"))

bins <- depth %>%
    inner_join(bin_ann, by = "bin_id") %>%
    filter_bin_quality() %>%
    filter(!is.na(species), species != "", depth > 0, sampleID %in% clin$sampleID)

rel_species_assembly <- bins %>%
    group_by(sampleID) %>% mutate(tot = sum(depth)) %>%
    group_by(sampleID, species, tot) %>%
    summarise(d = sum(depth), .groups = "drop") %>%
    mutate(rel = d / tot)

n_assembly_samples <- n_distinct(bins$sampleID)
pseudo_assembly <- min(rel_species_assembly$rel[rel_species_assembly$rel > 0]) / 2
cat(sprintf("Assembly: %d samples with >=1 HQ bin\n", n_assembly_samples))

# ── MetaPhlAn source: read-based relative abundance ───────────────────────────
abund <- readRDS("data/HELIUS/shotgun_abundance.RDS")
keep_samples_mp <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep_samples_mp, , drop = FALSE]
cat(sprintf("MetaPhlAn: %d samples matched to baseline clinical data\n", nrow(ab)))
pseudo_mp <- min(ab[ab > 0], na.rm = TRUE) / 2

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-SPECIES MODEL FITS, BOTH SOURCES
# ══════════════════════════════════════════════════════════════════════════════

fit_one <- function(dat, exposure_col, outcome, binary) {
    dat$y <- dat[[outcome]]
    dat$x <- dat[[exposure_col]]
    dat <- dat %>% filter(!is.na(y), !is.na(x), !is.na(Age), !is.na(Sex))
    if (outcome %in% outcomes_lm) dat <- dat %>% filter(AntiHT == "No")
    if (nrow(dat) < 20) return(NULL)
    fm <- as.formula(paste("y ~ x +", paste(covars, collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!"x" %in% rownames(cf)) return(NULL)
    tibble(n = nobs(mod), estimate = cf["x", 1], se = cf["x", 2], pval = cf["x", 4])
}

# Wraps fit_one so a dropped fit (NULL, e.g. n < 20) still yields a row with
# the outcome name attached and NAs for the estimate, instead of breaking the
# downstream mutate/bind_rows chain.
fit_one_labelled <- function(dat, exposure_col, outcome, binary) {
    r <- fit_one(dat, exposure_col, outcome, binary)
    if (is.null(r)) r <- tibble(n = NA_integer_, estimate = NA_real_, se = NA_real_, pval = NA_real_)
    r %>% mutate(outcome = outcome)
}

test_assembly_species <- function(sp) {
    rel <- rel_species_assembly %>% filter(species == sp) %>% select(sampleID, rel)
    prevalence <- nrow(rel) / n_assembly_samples
    dat <- clin %>%
        left_join(rel, by = "sampleID") %>%
        mutate(log_rel = log10(replace_na(rel, 0) + pseudo_assembly))
    bind_rows(
        map_dfr(outcomes_lm,  ~ fit_one_labelled(dat, "log_rel", .x, FALSE)),
        map_dfr(outcomes_bin, ~ fit_one_labelled(dat, "log_rel", .x, TRUE))
    ) %>% mutate(species = sp, source = "assembly", prevalence = prevalence, n_present = nrow(rel))
}

test_metaphlan_species <- function(sp) {
    if (is.na(sp) || !sp %in% colnames(ab)) return(NULL)
    rel <- tibble(sampleID = rownames(ab), rel = ab[, sp])
    prevalence <- mean(rel$rel > 0, na.rm = TRUE)
    dat <- clin %>%
        inner_join(rel, by = "sampleID") %>%
        mutate(log_rel = log10(rel + pseudo_mp))
    bind_rows(
        map_dfr(outcomes_lm,  ~ fit_one_labelled(dat, "log_rel", .x, FALSE)),
        map_dfr(outcomes_bin, ~ fit_one_labelled(dat, "log_rel", .x, TRUE))
    ) %>% mutate(species = sp, source = "metaphlan", prevalence = prevalence, n_present = sum(rel$rel > 0))
}

gtdb_species <- pairs %>% filter(!is.na(gtdb_species)) %>% pull(gtdb_species) %>% unique()
mp_species   <- pairs %>% filter(!is.na(mp_species)) %>% pull(mp_species) %>% unique()

res_assembly  <- map_dfr(gtdb_species, test_assembly_species)
res_metaphlan <- map_dfr(mp_species,   test_metaphlan_species)

res <- bind_rows(res_assembly, res_metaphlan)
write.csv2(res, file.path(out_dir, "species_bp_models.csv"), row.names = FALSE)

cat("\nAssembly-layer results (HQ bins, relative depth):\n")
print(as.data.frame(res_assembly %>% arrange(outcome, species) %>%
    select(species, outcome, n, n_present, prevalence, estimate, se, pval)))

cat("\nMetaPhlAn-layer results (read-based relative abundance):\n")
print(as.data.frame(res_metaphlan %>% arrange(outcome, species) %>%
    select(species, outcome, n, n_present, prevalence, estimate, se, pval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: PAIR-BY-PAIR COMPARISON
# ══════════════════════════════════════════════════════════════════════════════

# Map both species name columns onto the results, so a species tested under
# either name joins to the pair/side it belongs to.
pair_key <- bind_rows(
    pairs %>% filter(!is.na(gtdb_species)) %>% transmute(group_pair, side, species = gtdb_species, source = "assembly"),
    pairs %>% filter(!is.na(mp_species))   %>% transmute(group_pair, side, species = mp_species,   source = "metaphlan")
) %>% distinct()

res_annot <- res %>% inner_join(pair_key, by = c("species", "source"))
write.csv2(res_annot, file.path(out_dir, "species_bp_models_annotated.csv"), row.names = FALSE)

cat("\n== Side-by-side comparison, by pair / source / outcome ==\n")
print(as.data.frame(res_annot %>%
    arrange(group_pair, outcome, source, side, species) %>%
    select(group_pair, side, species, source, outcome, n, prevalence, estimate, pval)))

# Pooled (inverse-variance weighted) estimate per side x pair x outcome x
# source — the direct test of "do side A and side B diverge".
pooled_side <- res_annot %>%
    filter(is.finite(se), se > 0) %>%
    group_by(group_pair, side, source, outcome) %>%
    summarise(k = n(), pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)), .groups = "drop") %>%
    mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)))

contrast_side <- pooled_side %>%
    select(group_pair, source, outcome, side, pooled, se_pooled) %>%
    pivot_wider(names_from = side, values_from = c(pooled, se_pooled)) %>%
    filter(!is.na(pooled_A), !is.na(pooled_B)) %>%
    mutate(diff = pooled_A - pooled_B,
           se_diff = sqrt(se_pooled_A^2 + se_pooled_B^2),
           pval_diff = 2 * pnorm(-abs(diff / se_diff)))

write.csv2(pooled_side, file.path(out_dir, "pooled_by_side.csv"), row.names = FALSE)
write.csv2(contrast_side, file.path(out_dir, "side_a_vs_side_b_contrast.csv"), row.names = FALSE)

cat("\nPooled effect per side (A vs B) by pair/source/outcome:\n")
print(as.data.frame(pooled_side %>% arrange(group_pair, outcome, source, side)))
cat("\nSide A vs side B contrast (positive diff = A more positive than B):\n")
print(as.data.frame(contrast_side %>%
    select(group_pair, source, outcome, pooled_A, pooled_B, diff, pval_diff)))

# ── Forest plot: one panel per group_pair, points per species, coloured by side,
#    faceted by source x outcome, so assembly and MetaPhlAn sit side by side ───
grp_cols <- c(A = "#E64B35", B = "#4DBBD5")

plot_pair <- function(gp) {
    d <- res_annot %>% filter(group_pair == gp, outcome %in% outcomes_lm,
                              is.finite(se), se > 0)
    if (nrow(d) == 0) return(invisible(NULL))
    ord <- d %>% distinct(species, side) %>% arrange(side, species) %>% pull(species)
    d <- d %>% mutate(species = factor(species, levels = rev(ord)),
                      lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                      sig = if_else(pval < 0.05, "p < 0.05", "ns"))
    p <- ggplot(d, aes(x = estimate, y = species, colour = side)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
        geom_point(aes(shape = sig), size = 2.2) +
        facet_grid(source ~ outcome, scales = "free_x") +
        scale_colour_manual(values = grp_cols, name = "Side") +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "mmHg (or logOR for HT_BPMed) per log10 relative abundance", y = NULL,
             title = sprintf("%s - targeted species-pair comparison vs BP", gp),
             subtitle = "Assembly (HQ bin depth) and MetaPhlAn (read abundance), each adjusted for age + sex") +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
    ggsave(file.path(out_dir, sprintf("forest_%s.pdf", gp)), p, width = 11,
          height = max(4, 1.2 + 0.5 * n_distinct(d$species)))
}

walk(unique(pairs$group_pair), plot_pair)

cat("\nDone. Outputs in", out_dir, "\n")
cat("Read side_a_vs_side_b_contrast.csv for the direct A-vs-B divergence test,\n")
cat("and prefer the metaphlan rows: assembly-layer species prevalence here is\n")
cat("well under 10%, so those estimates are reported for traceability to the\n")
cat("gene-content layer but are underpowered on their own.\n")
