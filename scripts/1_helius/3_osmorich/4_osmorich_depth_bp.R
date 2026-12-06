# HELIUS — osmoadaptation gene carriage vs blood pressure, using bin depth as abundance
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Replaces MetaPhlAn abundance with per-sample bin depth
# (bin_depths_summary_{1,2,3}.tsv), which is keyed on the same bin_id as the
# per-bin gene calls (annotate_gene_counts.tsv) and the GTDB-Tk taxonomy. That
# removes the GTDB-to-MetaPhlAn name bridge, so sp<digits> placeholder taxa are
# testable here and no carrier call is lost to name matching.
#
# Each co-assembly group pools one participant's two visits, so a bin's gene
# content is per participant, but its depth is reported per visit. Baseline
# depth is therefore usable as a per-visit abundance for a fixed bin set.
#
# Primary exposure, which only bin depth makes possible: the depth-weighted mean
# osmo-richness of a participant's own binned community,
#   sum(depth_b * richness_b) / sum(depth_b)
# i.e. do the bugs that are actually abundant in this person carry many
# osmoadaptation genes. Compared against the unweighted mean over the same bins,
# which isolates what the depth weighting contributes.
#
# Gene panel: no detector filter; class per family from scripts/detector_classes.R
# (annotate-scale benchmark, refdb v9). Housekeeping held out as in the catalogue.
# Bins: MIMAG-HQ with a GTDB-Tk genus call.
# Models: y ~ exposure + Age + Sex + n_bins, where n_bins carries
# binning success, which drives both detection and the weighting.
#
# Section 1: Bin depth, taxonomy and per-bin osmo-richness
# Section 2: Per-sample community exposures
# Section 3: Per-taxon depth abundance, in the GTDB namespace
# Section 4: Within-genus strain contrast
# Section 5: Does a richer osmoadaptation repertoire buy abundance?
#
# Section 4 is the test that cannot be confounded by which genera a participant
# carries: within one genus, participants differ in how osmo-rich their own
# strain of it is (Dialister strains span 2-10 of the 23 families), so the model is
# fitted among carriers of that genus only. Per-genus slopes are pooled by
# inverse-variance meta-analysis. Within-sample contrasts are not available —
# only 3.3% of
# sample x genus pairs have two or more bins.
#
# "Richness" throughout this folder means the COUNT OF OSMOADAPTATION GENE
# FAMILIES a genome carries, never taxonomic or species richness.
#
# The genus's own depth is reported both ways, because which one is right
# depends on the mechanism: as a confounder it should be adjusted out, but if
# osmo-rich strains reach a higher abundance BECAUSE they tolerate salt better
# it is a mediator and adjusting for it blocks the path under test. `total` is
# primary; Section 5 tests the richness -> abundance link that distinction rests
# on, and whether it strengthens with dietary sodium.

library(tidyverse)
library(ggthemes)
library(ggsci)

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
out_dir <- cohort_out("results/1_helius/3_osmorich/osmorich_depth_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr         <- 0.10
covars             <- c("Age", "Sex")
tech_covar         <- "n_bins"
outcomes_lm        <- c("SBP", "DBP", "MAP")
outcomes_bin       <- c("HT_BPMed")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BIN DEPTH, TAXONOMY AND PER-BIN OSMO-RICHNESS
# ══════════════════════════════════════════════════════════════════════════════

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq))

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built annotate_gene_counts.tsv (v9).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
source("scripts/bin_quality.R")
genes_excluded <- character(0)

gene_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded)

report_detector_classes(unique(gene_long$gene))
panel        <- report_panel(unique(gene_long$gene))
n_osmo_panel <- length(panel$core)

bin_rich <- gene_long %>%
    mutate(present = value > 0) %>%
    group_by(bin_id) %>%
    summarise(osmo_rich      = sum(present & gene %in% panel$core),
              osmo_rich_full = sum(present & !gene %in% housekeeping_genes),
              .groups = "drop")

depth <- map_dfr(1:3, function(b)
    suppressWarnings(read_tsv(sprintf("data/HELIUS/bin_depths_summary_%d.tsv", b),
                              show_col_types = FALSE)) %>%
        pivot_longer(-bin, names_to = "sampleID", values_to = "depth") %>%
        filter(!is.na(depth))) %>%
    mutate(bin_id = str_remove(bin, "[.]fa$")) %>%
    filter(!str_detect(bin, "Unbinned"))

cat(sprintf("Depth rows: %d | bins: %d | samples: %d\n",
            nrow(depth), n_distinct(depth$bin_id), n_distinct(depth$sampleID)))

bins <- depth %>%
    inner_join(bin_ann, by = "bin_id") %>%
    inner_join(bin_rich, by = "bin_id") %>%
    filter_bin_quality() %>%
    filter(!is.na(genus), genus != "")

cat(sprintf("MIMAG-HQ classified bin x sample rows: %d | samples: %d\n",
            nrow(bins), n_distinct(bins$sampleID)))
cat(sprintf("Per-bin osmo-richness: median %d, IQR %d-%d, max %d\n",
            median(bins$osmo_rich), quantile(bins$osmo_rich, .25),
            quantile(bins$osmo_rich, .75), max(bins$osmo_rich)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-SAMPLE COMMUNITY EXPOSURES
# ══════════════════════════════════════════════════════════════════════════════

# depth_frac weights each bin by its share of the sample's total binned depth,
# so the weighted mean is on the same scale (families carried) as the unweighted
# one and the two are directly comparable.
sample_exp <- bins %>%
    group_by(sampleID) %>%
    summarise(n_bins            = n(),
              total_depth       = sum(depth),
              osmo_weighted     = if (sum(depth) > 0) sum(depth * osmo_rich) / sum(depth) else NA_real_,
              osmo_unweighted   = mean(osmo_rich),
              carrier_depth_frac = if (sum(depth) > 0) sum(depth[osmo_rich >= 5]) / sum(depth) else NA_real_,
              gs_weighted       = if (sum(depth) > 0) sum(depth * as.numeric(genome_size)) / sum(depth) else NA_real_,
              .groups = "drop") %>%
    filter(!is.na(osmo_weighted))

write.csv2(sample_exp, file.path(out_dir, "sample_exposures.csv"), row.names = FALSE)
cat(sprintf("\nSamples with exposures: %d\n", nrow(sample_exp)))
cat(sprintf("osmo_weighted: mean %.2f (SD %.2f) | osmo_unweighted: mean %.2f (SD %.2f) | r = %.2f\n",
            mean(sample_exp$osmo_weighted), sd(sample_exp$osmo_weighted),
            mean(sample_exp$osmo_unweighted), sd(sample_exp$osmo_unweighted),
            cor(sample_exp$osmo_weighted, sample_exp$osmo_unweighted)))

clin <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

df <- clin %>% inner_join(sample_exp, by = "sampleID")
cat(sprintf("Baseline participants with depth exposures: %d\n", nrow(df)))

fit_one <- function(dat, exposure, outcome, binary, extra = character()) {
    fm <- as.formula(paste(outcome, "~", paste(c(exposure, covars, extra), collapse = " + ")))
    mod <- if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(outcome = outcome, exposure = exposure, n = nobs(mod),
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

exposures <- c("osmo_weighted", "osmo_unweighted", "carrier_depth_frac", "gs_weighted")

res_comm <- bind_rows(
    map_dfr(outcomes_lm, function(o) map_dfr(exposures, function(e) bind_rows(
        fit_one(df, e, o, FALSE) %>% mutate(spec = "crude"),
        fit_one(df, e, o, FALSE, extra = tech_covar) %>% mutate(spec = "+ n_bins")))),
    map_dfr(outcomes_bin, function(o) map_dfr(exposures, function(e) bind_rows(
        fit_one(df, e, o, TRUE) %>% mutate(spec = "crude"),
        fit_one(df, e, o, TRUE, extra = tech_covar) %>% mutate(spec = "+ n_bins"))))
) %>%
    group_by(outcome, spec) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    select(outcome, exposure, spec, n, estimate, se, pval, qval) %>%
    arrange(outcome, exposure, spec)

write.csv2(res_comm, file.path(out_dir, "community_exposure_models.csv"), row.names = FALSE)
cat("\nCommunity-level exposures vs BP (gs_weighted is the genome-size control):\n")
print(as.data.frame(res_comm))

p_comm <- res_comm %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = estimate, y = exposure, colour = spec)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se),
                    position = position_dodge(width = 0.5)) +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_npg() +
    labs(x = "mmHg per unit exposure", y = NULL, colour = NULL,
         title = "Depth-weighted osmoadaptation carriage vs baseline blood pressure",
         subtitle = sprintf("n = %d participants", nrow(df))) +
    theme_Publication()
ggsave(file.path(out_dir, "community_exposure_forest.pdf"), p_comm, width = 11, height = 5)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: PER-TAXON DEPTH ABUNDANCE, IN THE GTDB NAMESPACE
# ══════════════════════════════════════════════════════════════════════════════

# relative depth within sample, so taxa are comparable across samples of
# different sequencing depth and binning yield
taxon_rel <- function(rank_col) {
    bins %>%
        group_by(sampleID) %>%
        mutate(tot = sum(depth)) %>%
        group_by(sampleID, taxon = .data[[rank_col]], tot) %>%
        summarise(d = sum(depth), .groups = "drop") %>%
        mutate(rel = if_else(tot > 0, d / tot, NA_real_)) %>%
        filter(!is.na(rel), !is.na(taxon), taxon != "")
}

model_rank <- function(rank_col, label) {
    tr <- taxon_rel(rank_col) %>% filter(sampleID %in% df$sampleID)
    nsamp <- n_distinct(tr$sampleID)
    prev <- tr %>% group_by(taxon) %>%
        summarise(prevalence = sum(rel > 0) / nsamp, mean_rel = mean(rel), .groups = "drop")
    keep <- prev %>% filter(prevalence >= detect_thr) %>% pull(taxon)
    cat(sprintf("\n%s passing prevalence >=%.0f%% of %d samples: %d (of %d)\n",
                label, detect_thr * 100, nsamp, length(keep), nrow(prev)))
    if (length(keep) == 0) return(NULL)

    rich <- bins %>% group_by(taxon = .data[[rank_col]]) %>%
        summarise(taxon_osmo_rich = median(osmo_rich), .groups = "drop")

    pseudo <- min(tr$rel[tr$rel > 0], na.rm = TRUE) / 2
    wide <- tr %>% filter(taxon %in% keep) %>%
        mutate(key = make.names(taxon), log_rel = log10(rel + pseudo)) %>%
        select(sampleID, key, log_rel) %>%
        pivot_wider(names_from = key, values_from = log_rel, values_fill = log10(pseudo))

    dd <- df %>% inner_join(wide, by = "sampleID")
    keys <- intersect(make.names(keep), names(dd))

    bind_rows(
        map_dfr(outcomes_lm, function(o)
            map_dfr(keys, ~ fit_one(dd, .x, o, FALSE, extra = tech_covar))),
        map_dfr(outcomes_bin, function(o)
            map_dfr(keys, ~ fit_one(dd, .x, o, TRUE, extra = tech_covar)))
    ) %>%
        left_join(tibble(exposure = make.names(keep), taxon = keep), by = "exposure") %>%
        left_join(prev, by = "taxon") %>%
        left_join(rich, by = "taxon") %>%
        group_by(outcome) %>%
        mutate(qval = p.adjust(pval, method = "BH")) %>%
        ungroup() %>%
        mutate(rank = label) %>%
        arrange(outcome, pval)
}

res_tax <- bind_rows(model_rank("genus", "Genera"), model_rank("species", "Species"))
write.csv2(res_tax, file.path(out_dir, "taxon_depth_bp_models.csv"), row.names = FALSE)

cat("\nFDR-significant taxon-BP associations (q < 0.05):\n")
print(as.data.frame(res_tax %>% filter(qval < 0.05) %>%
                        select(rank, outcome, taxon, taxon_osmo_rich, prevalence,
                               estimate, se, pval, qval)))

cat("\nTop 3 per rank and outcome:\n")
print(as.data.frame(res_tax %>% group_by(rank, outcome) %>% slice_min(pval, n = 3) %>% ungroup() %>%
                        select(rank, outcome, taxon, taxon_osmo_rich, estimate, se, pval, qval)))

# does a taxon's own osmo-richness predict its BP association, in the namespace
# where nothing was lost to name matching
stage2 <- res_tax %>%
    filter(is.finite(se), se > 0) %>%
    group_by(rank, outcome) %>%
    filter(n() >= 10) %>%
    summarise(n_taxa = n(),
              slope = coef(summary(lm(estimate ~ taxon_osmo_rich, weights = 1 / se^2)))["taxon_osmo_rich", 1],
              se_slope = coef(summary(lm(estimate ~ taxon_osmo_rich, weights = 1 / se^2)))["taxon_osmo_rich", 2],
              pval = coef(summary(lm(estimate ~ taxon_osmo_rich, weights = 1 / se^2)))["taxon_osmo_rich", 4],
              .groups = "drop")
write.csv2(stage2, file.path(out_dir, "taxon_richness_stage2.csv"), row.names = FALSE)
cat("\nStage 2 — taxon osmo-richness as a predictor of its BP association:\n")
print(as.data.frame(stage2))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: WITHIN-GENUS STRAIN CONTRAST
# ══════════════════════════════════════════════════════════════════════════════

min_carriers <- 40   # participants carrying the genus, for a 6-term model

# per sample x genus: depth-weighted richness of that participant's strains of
# the genus, and the genus's share of the sample's total binned depth
genus_strain <- bins %>%
    filter(sampleID %in% df$sampleID, depth > 0) %>%
    group_by(sampleID) %>%
    mutate(tot = sum(depth)) %>%
    group_by(sampleID, genus, tot) %>%
    summarise(g_osmo_genes    = sum(depth * osmo_rich) / sum(depth),
              g_compl   = weighted.mean(as.numeric(completeness), depth),
              g_gsize   = weighted.mean(as.numeric(genome_size), depth),
              g_depth   = sum(depth),
              n_g_bins  = n(),
              .groups = "drop") %>%
    mutate(g_rel = g_depth / tot)

cat(sprintf("\nSample x genus pairs: %d | with >=2 bins: %.1f%%\n",
            nrow(genus_strain), 100 * mean(genus_strain$n_g_bins >= 2)))

genus_elig <- genus_strain %>%
    group_by(genus) %>%
    summarise(n_carriers = n(), sd_osmo_genes = sd(g_osmo_genes),
              min_osmo_genes = min(g_osmo_genes), max_osmo_genes = max(g_osmo_genes), .groups = "drop") %>%
    filter(n_carriers >= min_carriers, !is.na(sd_osmo_genes), sd_osmo_genes > 0)

cat(sprintf("Genera with >=%d carriers and richness variation: %d\n",
            min_carriers, nrow(genus_elig)))
write.csv2(genus_elig %>% arrange(desc(n_carriers)),
           file.path(out_dir, "within_genus_eligible.csv"), row.names = FALSE)

# One model per genus, among its carriers only, in two specifications. If an
# osmo-rich strain reaches a higher abundance because it tolerates salt better,
# then the genus's own depth is a MEDIATOR of the richness-BP path, not a
# confounder of it, and adjusting for it blocks the very pathway of interest.
#   total  = no depth term; richness is free to act through abundance
#   direct = + log10(g_rel); the part of the effect NOT running through abundance
# `total` is the primary estimate; the gap between the two is what runs through
# abundance. Section 5 tests the richness -> abundance link that this rests on.
fit_within <- function(g, outcome, binary, exposure = "g_osmo_genes", adjust_depth = FALSE) {
    dat <- genus_strain %>% filter(genus == g) %>%
        mutate(log_g_rel = log10(g_rel)) %>%
        inner_join(df %>% select(sampleID, all_of(c(outcome, covars, tech_covar))),
                   by = "sampleID")
    if (n_distinct(dat[[exposure]]) < 2) return(NULL)
    terms <- c(exposure, covars, tech_covar, if (adjust_depth) "log_g_rel")
    fm <- as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(genus = g, outcome = outcome, exposure = exposure,
           spec = if (adjust_depth) "direct (depth adjusted)" else "total (depth free)",
           n = nobs(mod),
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

grid_within <- expand_grid(exposure = c("g_osmo_genes", "g_gsize"), adjust_depth = c(FALSE, TRUE))

within_res <- bind_rows(
    map_dfr(outcomes_lm, function(o) map_dfr(genus_elig$genus, function(g)
        pmap_dfr(grid_within, function(exposure, adjust_depth)
            fit_within(g, o, FALSE, exposure, adjust_depth)))),
    map_dfr(outcomes_bin, function(o) map_dfr(genus_elig$genus, function(g)
        pmap_dfr(grid_within, function(exposure, adjust_depth)
            fit_within(g, o, TRUE, exposure, adjust_depth))))
) %>%
    left_join(genus_elig %>% select(genus, n_carriers, sd_osmo_genes), by = "genus") %>%
    group_by(outcome, exposure, spec) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    arrange(outcome, exposure, spec, pval)

write.csv2(within_res, file.path(out_dir, "within_genus_models.csv"), row.names = FALSE)

cat("\nWithin-genus strain osmo-gene count vs BP — FDR-significant (q < 0.05):\n")
print(as.data.frame(within_res %>% filter(exposure == "g_osmo_genes", qval < 0.05) %>%
                        select(outcome, spec, genus, n, estimate, se, pval, qval)))

cat("\nTop 3 genera per outcome (strain osmo-gene count, total effect):\n")
print(as.data.frame(within_res %>%
                        filter(exposure == "g_osmo_genes", spec == "total (depth free)") %>%
                        group_by(outcome) %>% slice_min(pval, n = 3) %>% ungroup() %>%
                        select(outcome, genus, n, estimate, se, pval, qval)))

# pooled within-genus effect: inverse-variance fixed-effect meta-analysis of the
# per-genus slopes, with Cochran's Q and I^2 for heterogeneity
meta_pool <- within_res %>%
    filter(is.finite(se), se > 0) %>%
    group_by(outcome, exposure, spec) %>%
    summarise(k = n(),
              pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)),
              Q = sum((estimate - sum(estimate / se^2) / sum(1 / se^2))^2 / se^2),
              .groups = "drop") %>%
    mutate(z = pooled / se_pooled,
           pval = 2 * pnorm(-abs(z)),
           I2 = pmax(0, 100 * (Q - (k - 1)) / Q),
           p_het = pchisq(Q, df = k - 1, lower.tail = FALSE))

write.csv2(meta_pool, file.path(out_dir, "within_genus_meta.csv"), row.names = FALSE)
cat("\nPooled within-genus effect (g_gsize is the genome-size control):\n")
print(as.data.frame(meta_pool))

# All eligible genera, ordered by estimate — NOT filtered by p-value, which
# would show a wall of hits and misrepresent a null. The pooled estimate and its
# CI are drawn as the reference band so the headline is on the figure.
plot_dat <- within_res %>%
    filter(exposure == "g_osmo_genes", spec == "total (depth free)", outcome %in% outcomes_lm) %>%
    mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
           genus_lab = fct_reorder(paste0(genus, "__", outcome), estimate))

# the pooled CI is narrower than the line that marks it, so it is also written
# out as a label — that number is the result the figure exists to show
pooled_dat <- meta_pool %>%
    filter(exposure == "g_osmo_genes", spec == "total (depth free)", outcome %in% outcomes_lm) %>%
    mutate(lo = pooled - 1.96 * se_pooled, hi = pooled + 1.96 * se_pooled,
           lab = sprintf("pooled %+.2f mmHg\n95%% CI %.2f to %+.2f\np = %.2f",
                         pooled, lo, hi, pval))

p_within <- ggplot(plot_dat, aes(x = estimate, y = genus_lab)) +
    geom_rect(data = pooled_dat, inherit.aes = FALSE,
              aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf),
              fill = "#E64B35", alpha = 0.15) +
    geom_vline(data = pooled_dat, aes(xintercept = pooled),
               colour = "#E64B35", linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = "grey65",
                   linewidth = 0.3) +
    geom_point(aes(size = 1 / se), colour = "grey20", alpha = 0.8) +
    geom_label(data = pooled_dat, inherit.aes = FALSE,
               aes(x = 29, y = 1, label = lab), hjust = 1, vjust = 0,
               size = 2.6, label.size = 0.2, fill = "white", colour = "#E64B35") +
    facet_wrap(~ outcome, scales = "free_y") +
    scale_y_discrete(labels = function(x) str_remove(x, "__.*$")) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    coord_cartesian(xlim = c(-30, 30)) +
    labs(x = "Change in blood pressure (mmHg) per extra osmoadaptation gene family in a participant's strain",
         y = NULL,
         title = "Within-genus osmoadaptation gene count vs baseline blood pressure",
         subtitle = paste0("One regression per genus, fitted among that genus's carriers only ",
                           "(n = 40-256), genus abundance left free.\n",
                           "Abundance is a mediator of this path, not a confounder: ",
                           "the depth-adjusted direct effect is in within_genus_models.csv.\n",
                           "All ", nrow(genus_elig), " eligible genera shown, ordered by estimate. ",
                           "Red line = inverse-variance pooled effect, band = its 95% CI.")) +
    theme_Publication() +
    theme(axis.text.y = element_text(size = rel(0.45)),
          panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "within_genus_forest.pdf"), p_within, width = 13, height = 12)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: DOES A RICHER OSMOADAPTATION REPERTOIRE BUY ABUNDANCE?
# ══════════════════════════════════════════════════════════════════════════════

# The mediation reading of Section 4 assumes osmo-rich strains reach a higher
# abundance. That link is testable on its own: within a genus, does a carrier's
# a carrier's osmo-gene count predict how much of their community that genus makes up? If
# this is null, the depth adjustment in `direct` was harmless and abundance is
# not on the path.
# A bin's gene count rises with how complete its genome is, and completeness
# also tracks depth, so this link must be run with and without that adjustment.
# Completeness is the right control and genome size is not: genus explains 72%
# of genome size but only 18% of completeness, so genome size is largely a
# phylogenetic trait and adjusting for it would remove real between-strain
# biology. It is kept only as a third specification, to show it adds nothing.
#
# The control EXPOSURE is depth-weighted genome size. It used to be galE/murB
# carriage, on the reading that housekeeping carriage has no salt
# interpretation; galE, murB and mazG are in the panel because their
# combination is reported to induce osmoadaptation, so they were never inert.
# Genome size has the property the control needs and the genes did not: it
# drives any per-bin gene count and means nothing about salt. If it behaves
# like the osmo-gene count, the link is assembly.
quality_terms <- list("unadjusted"                    = character(),
                      "+ completeness"                = "g_compl",
                      "+ completeness & genome size"  = c("g_compl", "g_gsize"))

fit_depth <- function(g, exposure = "g_osmo_genes", spec = "unadjusted") {
    dat <- genus_strain %>% filter(genus == g) %>%
        mutate(log_g_rel = log10(g_rel)) %>%
        inner_join(df %>% select(sampleID, all_of(c(covars, tech_covar))),
                   by = "sampleID")
    if (nrow(dat) < 30 || n_distinct(dat[[exposure]]) < 2) return(NULL)
    terms <- c(exposure, covars, tech_covar, quality_terms[[spec]])
    mod <- try(lm(as.formula(paste("log_g_rel ~", paste(terms, collapse = " + "))),
                  data = dat), silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(genus = g, exposure = exposure, spec = spec, n = nobs(mod),
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

grid_depth <- expand_grid(exposure = c("g_osmo_genes", "g_gsize"),
                          spec = names(quality_terms))

depth_res <- map_dfr(genus_elig$genus, function(g)
    pmap_dfr(grid_depth, function(exposure, spec) fit_depth(g, exposure, spec))) %>%
    group_by(exposure, spec) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup()

depth_pool <- depth_res %>%
    filter(is.finite(se), se > 0) %>%
    group_by(exposure, spec) %>%
    summarise(k = n(),
              pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)),
              Q = sum((estimate - sum(estimate / se^2) / sum(1 / se^2))^2 / se^2),
              .groups = "drop") %>%
    mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)),
           I2 = pmax(0, 100 * (Q - (k - 1)) / Q))

write.csv2(depth_res, file.path(out_dir, "within_genus_richness_to_depth.csv"), row.names = FALSE)
write.csv2(depth_pool, file.path(out_dir, "within_genus_richness_to_depth_meta.csv"), row.names = FALSE)
cat("\nDoes a strain's osmo-gene count predict the genus's relative depth? (pooled across genera)\n")
print(as.data.frame(depth_pool %>% arrange(exposure, match(spec, names(quality_terms)))))

# how far each quality term is really a taxonomic trait, which is what decides
# whether adjusting for it is legitimate
bins_common <- bins %>% group_by(genus) %>% filter(n() >= min_carriers) %>% ungroup()
tax_share <- tibble(
    variable = c("genome_size", "completeness"),
    r2_genus = c(summary(lm(as.numeric(genome_size) ~ genus, bins_common))$r.squared,
                 summary(lm(as.numeric(completeness) ~ genus, bins_common))$r.squared))
write.csv2(tax_share, file.path(out_dir, "quality_terms_taxonomic_share.csv"), row.names = FALSE)
cat("\nHow taxonomic is each quality term (R^2 of genus)?\n"); print(as.data.frame(tax_share))

# Adjustment-free check on the same question: keep only near-complete genomes,
# where there is little completeness left to confound, and fit unadjusted.
near_complete <- bins %>% filter(as.numeric(completeness) >= 90)
gs_nc <- near_complete %>%
    filter(sampleID %in% df$sampleID, depth > 0) %>%
    group_by(sampleID) %>% mutate(tot = sum(depth)) %>%
    group_by(sampleID, genus, tot) %>%
    summarise(g_osmo_genes = sum(depth * osmo_rich) / sum(depth),
              g_gsize      = weighted.mean(as.numeric(genome_size), depth),
              g_depth      = sum(depth), .groups = "drop") %>%
    mutate(log_g_rel = log10(g_depth / tot))

nc_pool <- map_dfr(c("g_osmo_genes", "g_gsize"), function(e) {
    el <- gs_nc %>% group_by(genus) %>%
        summarise(n = n(), s = sd(.data[[e]]), .groups = "drop") %>%
        filter(n >= 30, !is.na(s), s > 0)
    r <- map_dfr(el$genus, function(g) {
        dd <- gs_nc %>% filter(genus == g) %>%
            inner_join(df %>% select(sampleID, all_of(c(covars, tech_covar))), by = "sampleID")
        m <- try(lm(as.formula(paste("log_g_rel ~", paste(c(e, covars, tech_covar),
                                                          collapse = " + "))), dd), silent = TRUE)
        if (inherits(m, "try-error")) return(NULL)
        cf <- summary(m)$coefficients
        if (!e %in% rownames(cf)) return(NULL)
        tibble(estimate = cf[e, 1], se = cf[e, 2])
    }) %>% filter(is.finite(se), se > 0)
    tibble(exposure = e, k = nrow(r),
           pooled = sum(r$estimate / r$se^2) / sum(1 / r$se^2),
           se_pooled = sqrt(1 / sum(1 / r$se^2))) %>%
        mutate(pval = 2 * pnorm(-abs(pooled / se_pooled)))
})
write.csv2(nc_pool, file.path(out_dir, "richness_to_depth_near_complete.csv"), row.names = FALSE)
cat(sprintf("\nUnadjusted, near-complete genomes only (completeness >=90, %.0f%% of bins):\n",
            100 * mean(as.numeric(bins$completeness) >= 90)))
print(as.data.frame(nc_pool))

# The mechanism as stated is conditional on salt: osmo-rich strains should gain
# abundance specifically under high sodium intake. The exposure is ABSOLUTE
# sodium, because what reaches the gut lumen is the quantity of salt, not the
# proportion of the diet that is salt — so energy adjustment would answer a
# different question. Absolute intake is primary; the energy-adjusted residual
# and a calorie-covariate version follow as sensitivity analyses, since absolute
# FFQ sodium correlates 0.85 with TotalCalories and so partly indexes how much a
# person eats and under-reports. Available on a minority of the cohort, so this
# is a power-limited look, not a test the null of Section 4 rests on.
sod <- df %>%
    filter(!is.na(Sodium_g), !is.na(TotalCalories)) %>%
    mutate(sodium_abs   = Sodium_g,
           sodium_resid = resid(lm(Sodium_g ~ TotalCalories)))
cat(sprintf("\nParticipants with dietary sodium: %d of %d\n", nrow(sod), nrow(df)))
cat(sprintf("Absolute sodium (g/day): median %.2f, IQR %.2f-%.2f\n",
            median(sod$sodium_abs), quantile(sod$sodium_abs, .25), quantile(sod$sodium_abs, .75)))

genus_strain_sod <- genus_strain %>% filter(sampleID %in% sod$sampleID)
elig_sod <- genus_strain_sod %>% group_by(genus) %>%
    summarise(n = n(), sd_og = sd(g_osmo_genes), .groups = "drop") %>%
    filter(n >= 30, !is.na(sd_og), sd_og > 0)
cat(sprintf("Genera with >=30 carriers in that subset: %d\n", nrow(elig_sod)))

sodium_specs <- list(
    "absolute sodium (primary)"      = list(var = "sodium_abs",   extra = character()),
    "absolute + calorie covariate"   = list(var = "sodium_abs",   extra = "TotalCalories"),
    "energy-adjusted residual"       = list(var = "sodium_resid", extra = character()))

fit_inter <- function(g, sv, extra) {
    dat <- genus_strain_sod %>% filter(genus == g) %>%
        mutate(log_g_rel = log10(g_rel)) %>%
        inner_join(sod %>% select(sampleID, all_of(c(covars, tech_covar)),
                                  all_of(sv), any_of(extra)), by = "sampleID")
    if (nrow(dat) < 30 || n_distinct(dat$g_osmo_genes) < 2) return(NULL)
    rhs <- paste(c(paste0("g_osmo_genes * ", sv), covars, tech_covar, extra), collapse = " + ")
    mod <- try(lm(as.formula(paste("log_g_rel ~", rhs)), data = dat), silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    trm <- paste0("g_osmo_genes:", sv)
    if (!trm %in% rownames(cf)) return(NULL)
    tibble(genus = g, n = nobs(mod),
           estimate = cf[trm, 1], se = cf[trm, 2], pval = cf[trm, 4])
}

inter_res <- imap_dfr(sodium_specs, function(s, nm)
    map_dfr(elig_sod$genus, ~ fit_inter(.x, s$var, s$extra)) %>% mutate(spec = nm))

if (nrow(inter_res) > 0) {
    inter_pool <- inter_res %>%
        filter(is.finite(se), se > 0) %>%
        group_by(spec) %>%
        summarise(k = n(),
                  pooled = sum(estimate / se^2) / sum(1 / se^2),
                  se_pooled = sqrt(1 / sum(1 / se^2)), .groups = "drop") %>%
        mutate(lo = pooled - 1.96 * se_pooled, hi = pooled + 1.96 * se_pooled,
               pval = 2 * pnorm(-abs(pooled / se_pooled)),
               spec = factor(spec, levels = names(sodium_specs))) %>%
        arrange(spec)
    write.csv2(inter_res, file.path(out_dir, "richness_sodium_interaction.csv"), row.names = FALSE)
    write.csv2(inter_pool, file.path(out_dir, "richness_sodium_interaction_meta.csv"), row.names = FALSE)
    cat("\nOsmo-gene count x dietary sodium on genus depth (pooled; power-limited):\n")
    cat("  units: log10 relative depth per gene family per g/day sodium\n")
    print(as.data.frame(inter_pool))
}

cat("\nDone.\n")
