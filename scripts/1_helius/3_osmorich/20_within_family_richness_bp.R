# HELIUS — WITHIN-FAMILY osmoadaptation gene richness (count) vs blood pressure
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# 4_osmorich_depth_bp.R Section 4 tests, WITHIN ONE GENUS, whether a
# participant's own strain of that genus being richer in osmoadaptation genes
# (more gene families carried, g_osmo_genes) predicts their BP — fitted
# separately per genus among that genus's carriers, then pooled across
# genera by inverse-variance meta-analysis. That keeps genus (and everything
# that differs between genera: phylogeny, niche, genome size class) fixed by
# construction, at the cost of power: only genera with >=40 carriers and some
# within-genus richness variation are eligible (Section 4's genus_elig).
#
# This script applies the SAME within-taxon richness contrast at the FAMILY
# level instead of the genus level, exactly as 19_within_family_genecontent_
# bp_hba1c.R extended 17's per-species gene-presence design to pooling all
# species of a family together. Concretely: for each GTDB family, pool every
# eligible genus belonging to that family (from Section 4's genus_elig) into
# one model, with GENUS as a covariate — so the osmo-richness coefficient is
# identified from the part of the richness-BP relationship that holds WITHIN
# each genus, pooled across the family's genera, rather than confounded by
# which genus (and its baseline BP association) a participant happens to
# carry.
#
# Families with only one eligible genus reduce exactly to that genus's
# Section 4 model (genus term dropped, nothing pooled) — reported the same
# way, with n_genus = 1, so it is visible that no pooling occurred.
#
# Model, mirroring Section 4 exactly, with + genus added when a family has
# more than one eligible genus (dropped automatically otherwise):
#   total  = outcome ~ g_osmo_genes [+ genus] + Age + Sex + n_bins
#            (richness free to act through abundance)
#   direct = total + log10(g_rel)
#            (the part of the effect NOT running through the genus's own
#            abundance; abundance is a potential mediator, not a confounder,
#            see 4_osmorich_depth_bp.R's header for why)
# g_gsize (depth-weighted genome size) is carried through as the same
# non-salt-specific control used in Section 4 and Section 5 of that script.
# Antihypertensive users are EXCLUDED from the continuous BP outcomes
# (SBP/DBP/MAP), consistent with 19_within_family_genecontent_bp_hba1c.R's
# AntiHT handling; HT_BPMed keeps everyone.
#
# Section 1: Bin depth, taxonomy and per-bin osmo-richness (= 4's Section 1)
# Section 2: Per-sample x genus strain exposures (= 4's Section 2 genus_strain)
# Section 3: Family membership of the genera eligible for the within design
# Section 4: Within-family (pooled across genera) richness vs BP model fits
# Section 5: Pooled within-family meta-analysis, and a forest plot per family

library(tidyverse)
library(ggthemes)
library(ggsci)

source(file.path("scripts", "1_helius", "3_osmorich", "gene_panel.R"))
source("scripts/detector_classes.R")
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
out_dir <- cohort_out("results/1_helius/3_osmorich/within_family_richness_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars       <- c("Age", "Sex")
tech_covar   <- "n_bins"
outcomes_lm  <- c("SBP", "DBP", "MAP")
outcomes_bin <- c("HT_BPMed")
min_carriers <- 40   # same per-genus floor as 4_osmorich_depth_bp.R Section 4

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BIN DEPTH, TAXONOMY AND PER-BIN OSMO-RICHNESS (= script 4, Sec 1)
# ══════════════════════════════════════════════════════════════════════════════

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq))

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

bins <- depth %>%
    inner_join(bin_ann, by = "bin_id") %>%
    inner_join(bin_rich, by = "bin_id") %>%
    filter_bin_quality() %>%
    filter(!is.na(genus), genus != "", !is.na(family), family != "")

cat(sprintf("MIMAG-HQ classified bin x sample rows: %d | samples: %d | genera: %d | families: %d\n",
            nrow(bins), n_distinct(bins$sampleID), n_distinct(bins$genus), n_distinct(bins$family)))

genus_family <- bins %>% distinct(genus, family)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-SAMPLE x GENUS STRAIN EXPOSURES (= script 4, Sec 2 + genus_strain)
# ══════════════════════════════════════════════════════════════════════════════

sample_exp <- bins %>%
    group_by(sampleID) %>%
    summarise(n_bins = n(), .groups = "drop")

clin <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

df <- clin %>% inner_join(sample_exp, by = "sampleID")
cat(sprintf("Baseline participants with depth exposures: %d\n", nrow(df)))

genus_strain <- bins %>%
    filter(sampleID %in% df$sampleID, depth > 0) %>%
    group_by(sampleID) %>%
    mutate(tot = sum(depth)) %>%
    group_by(sampleID, genus, tot) %>%
    summarise(g_osmo_genes = sum(depth * osmo_rich) / sum(depth),
              g_gsize      = weighted.mean(as.numeric(genome_size), depth),
              g_depth      = sum(depth),
              n_g_bins     = n(),
              .groups = "drop") %>%
    mutate(g_rel = g_depth / tot) %>%
    left_join(genus_family, by = "genus")

genus_elig <- genus_strain %>%
    group_by(genus) %>%
    summarise(family = first(family), n_carriers = n(), sd_osmo_genes = sd(g_osmo_genes),
              .groups = "drop") %>%
    filter(n_carriers >= min_carriers, !is.na(sd_osmo_genes), sd_osmo_genes > 0)

cat(sprintf("Genera eligible for the within-taxon richness contrast (>=%d carriers, richness varies): %d\n",
            min_carriers, nrow(genus_elig)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: FAMILY MEMBERSHIP OF THE GENERA ELIGIBLE FOR THE WITHIN DESIGN
# ══════════════════════════════════════════════════════════════════════════════
#
# A family is tested here only through its genera that already clear the
# genus-level eligibility bar (Section 4 of script 4) — pooling in a genus
# with 3 carriers and no richness variation would add noise, not power.
# Single-genus families are kept (n_genus = 1): their within-family model is
# identical to the genus-level one, reported for completeness so every
# family in the catalogue has one row, not just the ones where pooling
# changed anything.

family_membership <- genus_elig %>%
    group_by(family) %>%
    summarise(n_genus = n(), genera = paste(genus, collapse = ", "),
              n_carriers_total = sum(n_carriers), .groups = "drop") %>%
    arrange(desc(n_genus), desc(n_carriers_total))

write.csv2(family_membership, file.path(out_dir, "family_membership.csv"), row.names = FALSE)
cat(sprintf("\nFamilies with >=1 eligible genus: %d (of which %d have >=2 genera to pool)\n",
            nrow(family_membership), sum(family_membership$n_genus >= 2)))
print(as.data.frame(family_membership %>% filter(n_genus >= 2)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: WITHIN-FAMILY (POOLED ACROSS GENERA) RICHNESS VS BP MODEL FITS
# ══════════════════════════════════════════════════════════════════════════════

fit_within_family <- function(fam, outcome, binary, exposure = "g_osmo_genes", adjust_depth = FALSE) {
    fam_genera <- genus_elig %>% filter(family == fam) %>% pull(genus)
    dat <- genus_strain %>% filter(genus %in% fam_genera) %>%
        mutate(log_g_rel = log10(g_rel)) %>%
        inner_join(df %>% select(sampleID, all_of(c(outcome, covars, tech_covar)), any_of("AntiHT")),
                   by = "sampleID")
    if (!binary && "AntiHT" %in% names(dat)) dat <- dat %>% filter(AntiHT == "No")
    n_genus_fit <- n_distinct(dat$genus)
    if (nrow(dat) < min_carriers || n_distinct(dat[[exposure]]) < 2) return(NULL)

    terms <- c(exposure, if (n_genus_fit > 1) "genus", covars, tech_covar, if (adjust_depth) "log_g_rel")
    fm <- as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!exposure %in% rownames(cf)) return(NULL)
    tibble(family = fam, outcome = outcome, exposure = exposure,
           spec = if (adjust_depth) "direct (depth adjusted)" else "total (depth free)",
           n = nobs(mod), n_genus_fit = n_genus_fit,
           estimate = cf[exposure, 1], se = cf[exposure, 2], pval = cf[exposure, 4])
}

grid_within <- expand_grid(exposure = c("g_osmo_genes", "g_gsize"), adjust_depth = c(FALSE, TRUE))

within_fam_res <- bind_rows(
    map_dfr(outcomes_lm, function(o) map_dfr(family_membership$family, function(fam)
        pmap_dfr(grid_within, function(exposure, adjust_depth)
            fit_within_family(fam, o, FALSE, exposure, adjust_depth)))),
    map_dfr(outcomes_bin, function(o) map_dfr(family_membership$family, function(fam)
        pmap_dfr(grid_within, function(exposure, adjust_depth)
            fit_within_family(fam, o, TRUE, exposure, adjust_depth))))
) %>%
    left_join(family_membership %>% select(family, n_genus, n_carriers_total), by = "family") %>%
    group_by(outcome, exposure, spec) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    arrange(outcome, exposure, spec, pval)

write.csv2(within_fam_res, file.path(out_dir, "within_family_richness_models.csv"), row.names = FALSE)

cat("\nWithin-family osmo-gene richness vs BP — FDR-significant (q < 0.05):\n")
print(as.data.frame(within_fam_res %>% filter(exposure == "g_osmo_genes", qval < 0.05) %>%
                        select(outcome, spec, family, n, n_genus_fit, estimate, se, pval, qval)))

cat("\nTop 5 families per outcome (strain osmo-gene richness, total effect):\n")
print(as.data.frame(within_fam_res %>%
                        filter(exposure == "g_osmo_genes", spec == "total (depth free)") %>%
                        group_by(outcome) %>% slice_min(pval, n = 5) %>% ungroup() %>%
                        select(outcome, family, n, n_genus_fit, estimate, se, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: POOLED WITHIN-FAMILY META-ANALYSIS, AND A FOREST PLOT PER FAMILY
# ══════════════════════════════════════════════════════════════════════════════

meta_pool_fam <- within_fam_res %>%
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

write.csv2(meta_pool_fam, file.path(out_dir, "within_family_richness_meta.csv"), row.names = FALSE)
cat("\nPooled within-family effect across all eligible families (g_gsize is the genome-size control):\n")
print(as.data.frame(meta_pool_fam))

plot_dat <- within_fam_res %>%
    filter(exposure == "g_osmo_genes", spec == "total (depth free)", outcome %in% outcomes_lm) %>%
    mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
           fam_lab = fct_reorder(paste0(family, "__", outcome), estimate))

pooled_dat <- meta_pool_fam %>%
    filter(exposure == "g_osmo_genes", spec == "total (depth free)", outcome %in% outcomes_lm) %>%
    mutate(lo = pooled - 1.96 * se_pooled, hi = pooled + 1.96 * se_pooled,
           lab = sprintf("pooled %+.2f mmHg\n95%% CI %.2f to %+.2f\np = %.2f",
                         pooled, lo, hi, pval))

p_within_fam <- ggplot(plot_dat, aes(x = estimate, y = fam_lab)) +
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
         title = "Within-family osmoadaptation gene richness vs baseline blood pressure",
         subtitle = paste0("One regression per family, pooling every eligible genus of that family ",
                           "(genus added as a covariate when >=2 genera), AntiHT users excluded.\n",
                           "All ", nrow(family_membership), " eligible families shown, ordered by estimate. ",
                           "Red line = inverse-variance pooled effect across families, band = its 95% CI.")) +
    theme_Publication() +
    theme(axis.text.y = element_text(size = rel(0.55)),
          panel.grid.major.y = element_blank(),
          plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
ggsave(file.path(out_dir, "within_family_richness_forest.pdf"), p_within_fam, width = 13,
      height = max(6, 0.35 * n_distinct(plot_dat$fam_lab)))

# One forest plot PER multi-genus family, showing the genera it pools (the
# genus-level estimates from each genus's own carriers, for context) next to
# the family's pooled model — makes visible exactly what "within family"
# added over the genus-level view in 4_osmorich_depth_bp.R.
plot_family_detail <- function(fam) {
    fam_genera <- genus_elig %>% filter(family == fam) %>% pull(genus)
    if (length(fam_genera) < 2) return(invisible(NULL))
    genus_rows <- map_dfr(outcomes_lm, function(o) map_dfr(fam_genera, function(g) {
        dat <- genus_strain %>% filter(genus == g) %>%
            mutate(log_g_rel = log10(g_rel)) %>%
            inner_join(df %>% select(sampleID, all_of(c(o, covars, tech_covar)), any_of("AntiHT")),
                      by = "sampleID")
        if ("AntiHT" %in% names(dat)) dat <- dat %>% filter(AntiHT == "No")
        if (nrow(dat) < 10 || n_distinct(dat$g_osmo_genes) < 2) return(NULL)
        fm <- as.formula(paste(o, "~ g_osmo_genes +", paste(c(covars, tech_covar), collapse = " + ")))
        mod <- try(lm(fm, data = dat), silent = TRUE)
        if (inherits(mod, "try-error")) return(NULL)
        cf <- summary(mod)$coefficients
        if (!"g_osmo_genes" %in% rownames(cf)) return(NULL)
        tibble(outcome = o, row_lab = g, estimate = cf["g_osmo_genes", 1],
              se = cf["g_osmo_genes", 2], pval = cf["g_osmo_genes", 4], level = "genus")
    }))
    fam_rows <- within_fam_res %>%
        filter(family == fam, exposure == "g_osmo_genes", spec == "total (depth free)",
              outcome %in% outcomes_lm) %>%
        transmute(outcome, row_lab = sprintf("%s (pooled, all genera)", fam),
                  estimate, se, pval, level = "family")
    d <- bind_rows(genus_rows, fam_rows)
    if (nrow(d) == 0) return(invisible(NULL))
    ord <- c(sort(unique(genus_rows$row_lab)), unique(fam_rows$row_lab))
    d <- d %>% mutate(row_lab = factor(row_lab, levels = ord),
                      lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                      sig = if_else(pval < 0.05, "p < 0.05", "ns"))
    p <- ggplot(d, aes(x = estimate, y = row_lab, colour = level)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5) +
        geom_point(aes(shape = sig), size = 2.4) +
        facet_wrap(~ outcome, scales = "free_x") +
        scale_colour_manual(values = c(genus = "grey40", family = "#E64B35"), name = NULL) +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "mmHg per extra osmoadaptation gene family in a participant's strain", y = NULL,
             title = sprintf("%s - within-family richness vs BP, genera shown individually", fam),
             subtitle = "Grey: each genus fitted among its own carriers only. Red: the family-pooled model (genus covariate, total/depth-free spec).") +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
    safe_name <- gsub("[^A-Za-z0-9_]+", "_", fam)
    ggsave(file.path(out_dir, sprintf("forest_family_detail_%s.pdf", safe_name)), p, width = 11,
          height = max(4, 1.2 + 0.35 * n_distinct(d$row_lab)))
}

walk(family_membership %>% filter(n_genus >= 2) %>% pull(family), plot_family_detail)

cat("\nDone. Outputs in", out_dir, "\n")
cat("within_family_richness_models.csv mirrors 4_osmorich_depth_bp.R's\n")
cat("within_genus_models.csv, but pools every eligible genus of a family into\n")
cat("one model (genus added as a covariate for families with >=2 eligible\n")
cat("genera). within_family_richness_meta.csv pools those family-level effects\n")
cat("across all eligible families, same inverse-variance scheme as that\n")
cat("script's within_genus_meta.csv. forest_family_detail_<family>.pdf shows,\n")
cat("for each multi-genus family, the family-pooled estimate next to the\n")
cat("individual genus-level estimates it is built from.\n")
