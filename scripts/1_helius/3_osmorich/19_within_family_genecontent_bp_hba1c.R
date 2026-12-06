# HELIUS — WITHIN-FAMILY osmoadaptation gene presence vs BP and HbA1c
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# 17_within_species_genecontent_bp.R / 18_within_species_genecontent_hba1c.R
# test each gene within ONE species at a time. That is the cleanest possible
# contrast (phylogeny, genome size class and niche held fixed exactly), but
# for the 3 requested groups most individual species have too few HQ bins to
# fit anything at all — Section 2 of both scripts fits almost nothing for the
# 15 requested species individually.
#
# This script pools all species belonging to the SAME GTDB FAMILY into one
# model per gene, instead of one model per species:
#   Desulfovibrionaceae  (Desulfovibrio piger, Desulfovibrio sp900556755, and
#                          any other Desulfovibrionaceae species in the assembly)
#   Lactobacillaceae      (Lactobacillus delbrueckii, Limosilactobacillus spp.,
#                          Levilactobacillus brevis, Lacticaseibacillus spp.,
#                          and any other Lactobacillaceae species present)
#   Bacteroidaceae        (Prevotella, Paraprevotella and Phocaeicola species —
#                          in this GTDB taxonomy all three genera sit in one
#                          family, so the "Prevotella trio" pairing from
#                          16/17/18 IS the Bacteroidaceae family)
#
# "All species of the family together" means every species GTDB places in
# that family in this assembly, not just the species named in the original
# request — broader than requested_species in scripts 17/18.
#
# WHY POOLING ACROSS SPECIES NEEDS A SPECIES TERM IN THE MODEL. Simply
# pooling bins from different species and comparing carriers to non-carriers
# would reintroduce exactly the between-species confounding that motivated
# the within-species design in the first place (a between-species difference
# in BP/HbA1c could masquerade as a gene effect if, say, one species in the
# family happens to carry the gene more often than another). To keep the
# "within" logic while pooling for power, every model here includes species
# as a covariate (a fixed effect per species, dropped automatically when the
# family in question has only one eligible species, in which case this
# reduces exactly to the Section 2 model in scripts 17/18). The gene
# coefficient is then identified from the part of the carrier/non-carrier
# contrast that occurs WITHIN each species, pooled with inverse-variance
# weighting across species by the linear model machinery — the same logic as
# a stratified analysis, not a crude pool.
#
# This does not fully escape the caveat: if a gene is entirely present in
# one species of the family and entirely absent in another (not a strain
# level difference), the gene term and the species term for that species are
# aliased, and the model drops the gene coefficient as inestimable; this is
# reported as skipped_reason = "gene_aliased_with_species", not silently
# dropped.
#
# Two outcome sets, mirroring 17 and 18 (pooled across species within family,
# with a species covariate), but medicated participants are now EXCLUDED
# rather than adjusted for, for whichever outcome the medication directly
# targets:
#   BP:    outcome ~ gene_present + species + Age + Sex
#          SBP/DBP/MAP continuous, lm, antihypertensive users (AntiHT=="Yes")
#          EXCLUDED (their BP is a treated value, not a baseline trait);
#          HT_BPMed binary, glm binomial, all participants kept (it IS the
#          medication-use outcome, excluding users would remove every case).
#   HbA1c: HbA1c ~ gene_present + species + Age + Sex + BMI
#          metformin users (Metformin=="Yes") EXCLUDED — metformin is
#          prescribed specifically to lower HbA1c, so a user's HbA1c is a
#          treated value for the same reason AntiHT users are excluded from
#          BP; Metformin is dropped from the covariate list since it is
#          constant ("No") after exclusion.
#
# Section 1: Per-bin gene presence/absence (core panel), joined to BP + HbA1c
# Section 2: Requested families — per-gene pooled model fits (BP, then HbA1c)
# Section 3: Requested families — plots (BP, then HbA1c)
# Section 4: All other eligible families — same design, every gene
# Section 5: All other eligible families — plots, one per gene (genes as the
#            unit: every family tested for that gene, one PDF per gene)
# Section 6: All other eligible families — plots, one per family (families as
#            the unit: every gene tested for that family, one PDF per family,
#            same layout as Section 3 but for families beyond the 3 requested)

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
out_dir_bp    <- cohort_out("results/1_helius/3_osmorich/within_family_gene_presence_bp")
out_dir_hba1c <- cohort_out("results/1_helius/3_osmorich/within_family_gene_presence_hba1c")
dir.create(out_dir_bp, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_hba1c, recursive = TRUE, showWarnings = FALSE)

min_group_n <- 5   # floor PER GROUP (carriers and non-carriers each, pooled across species) to attempt a fit

requested_families <- tribble(
    ~family,               ~group_label,
    "Desulfovibrionaceae", "Desulfovibrionaceae",
    "Lactobacillaceae",    "Lactobacillaceae",
    "Bacteroidaceae",      "Bacteroidaceae (Prevotella/Paraprevotella/Phocaeicola)"
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PER-BIN GENE PRESENCE/ABSENCE, JOINED TO BP + HbA1c
# ══════════════════════════════════════════════════════════════════════════════

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq)) %>%
    filter_bin_quality()

genes_wide <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE)
cg <- core_genes(unique(genes_wide$gene))
cat(sprintf("Core osmoadaptation gene panel: %d genes (%s)\n",
            length(cg), paste(cg, collapse = ", ")))

gene_presence <- genes_wide %>%
    filter(gene %in% cg) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    transmute(bin_id, gene, present = value > 0)

bin_meta <- bin_ann %>%
    select(bin_id, family, species, participant_id, sample_baseline,
          completeness, contamination, genome_size) %>%
    filter(!is.na(species), species != "", !is.na(family), family != "",
          !is.na(sample_baseline))

dup_check <- bin_meta %>% count(species, sample_baseline) %>% filter(n > 1)
if (nrow(dup_check) > 0) {
    cat(sprintf("\n%d (species, participant) pairs have >1 HQ bin — keeping the first bin per pair:\n",
                nrow(dup_check)))
    bin_meta <- bin_meta %>% group_by(species, sample_baseline) %>% slice(1) %>% ungroup()
} else {
    cat("\nConfirmed: at most one HQ bin per participant per species — no collapsing needed.\n")
}

clin_bl <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

bin_meta_clin <- bin_meta %>%
    inner_join(clin_bl, by = c("sample_baseline" = "sampleID"))

cat(sprintf("Bins with a baseline participant match: %d\n", nrow(bin_meta_clin)))
cat(sprintf("Families represented: %d, species represented: %d\n",
            n_distinct(bin_meta_clin$family), n_distinct(bin_meta_clin$species)))

# ── Per (family, gene) carriage summary, pooled across species ───────────────
family_gene_summary <- gene_presence %>%
    inner_join(bin_meta_clin %>% select(bin_id, family, species), by = "bin_id") %>%
    group_by(family, gene) %>%
    summarise(n_bins = n(), n_species = n_distinct(species),
              n_carrier = sum(present), n_noncarrier = sum(!present),
              n_species_carrier = n_distinct(species[present]),
              n_species_noncarrier = n_distinct(species[!present]),
              .groups = "drop") %>%
    arrange(family, gene)
write.csv2(family_gene_summary, file.path(out_dir_bp, "family_gene_carriage_summary.csv"), row.names = FALSE)
write.csv2(family_gene_summary, file.path(out_dir_hba1c, "family_gene_carriage_summary.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# CORE FITTER — shared by BP and HbA1c, pooled across every species in `fam`
# ══════════════════════════════════════════════════════════════════════════════
# outcome ~ gene_present + species + covars. species is dropped automatically
# when only one species is eligible for that family (reduces to the Section 2
# model in scripts 17/18). If gene_present is aliased with the species terms
# (one species 100% carrier, the rest 100% non-carrier, or vice versa), the
# coefficient is inestimable and this is flagged, not silently NA.
#
# exclude_var/exclude_value: participants on a drug that directly changes the
# outcome are EXCLUDED, not just adjusted for — adjusting a BP model for
# antihypertensive use when BP is already being lowered by medication, or
# adjusting an HbA1c model for metformin when metformin is prescribed
# specifically to lower HbA1c, treats a cause of the outcome as a plain
# covariate and can mask or distort the gene-outcome relationship for exactly
# the people whose BP/HbA1c is most actively being managed. Excluding them
# removes that distortion at the cost of sample size (applied to every
# outcome, continuous or binary — HT_BPMed is itself the medication-use
# indicator for BP, so AntiHT exclusion is skipped for that outcome, see
# below).
fit_family_gene <- function(fam, g, outcomes, covars, binary_outcomes = character(0),
                            exclude_var = NULL, exclude_value = "Yes", exclude_for = NULL) {
    present_bins <- gene_presence %>% filter(gene == g, present) %>% pull(bin_id)
    d <- bin_meta_clin %>% filter(family == fam) %>%
        mutate(gene_present = bin_id %in% present_bins)

    summary_row <- tibble(family = fam, gene = g, n_bins = nrow(d),
                          n_species = n_distinct(d$species),
                          n_carrier = sum(d$gene_present), n_noncarrier = sum(!d$gene_present))

    fit_one <- function(outcome) {
        binary <- outcome %in% binary_outcomes
        need_cols <- c(outcome, covars)
        dd <- d %>% filter(if_all(all_of(need_cols), ~ !is.na(.)))
        if (!is.null(exclude_var) && outcome %in% exclude_for) {
            dd <- dd %>% filter(is.na(.data[[exclude_var]]) | .data[[exclude_var]] != exclude_value)
        }
        n_c  <- sum(dd$gene_present)
        n_nc <- sum(!dd$gene_present)
        n_sp <- n_distinct(dd$species)
        if (n_c < min_group_n || n_nc < min_group_n) {
            return(tibble(outcome = outcome, n = nrow(dd), n_species_fit = n_sp,
                          n_carrier_fit = n_c, n_noncarrier_fit = n_nc, estimate = NA_real_,
                          se = NA_real_, pval = NA_real_, skipped_reason = "group_below_floor"))
        }
        rhs <- "gene_present"
        if (n_sp > 1) rhs <- paste(rhs, "+ species")
        rhs <- paste(rhs, "+", paste(covars, collapse = " + "))
        fm <- as.formula(paste(outcome, "~", rhs))
        mod <- try(if (binary) glm(fm, data = dd, family = binomial) else lm(fm, data = dd),
                   silent = TRUE)
        cf_row <- "gene_presentTRUE"
        if (inherits(mod, "try-error")) {
            return(tibble(outcome = outcome, n = nrow(dd), n_species_fit = n_sp,
                          n_carrier_fit = n_c, n_noncarrier_fit = n_nc, estimate = NA_real_,
                          se = NA_real_, pval = NA_real_, skipped_reason = "model_fit_failed"))
        }
        cfm <- summary(mod)$coefficients
        if (!cf_row %in% rownames(cfm) || is.na(cfm[cf_row, 1])) {
            return(tibble(outcome = outcome, n = nrow(dd), n_species_fit = n_sp,
                          n_carrier_fit = n_c, n_noncarrier_fit = n_nc, estimate = NA_real_,
                          se = NA_real_, pval = NA_real_, skipped_reason = "gene_aliased_with_species"))
        }
        tibble(outcome = outcome, n = nobs(mod), n_species_fit = n_sp,
              n_carrier_fit = n_c, n_noncarrier_fit = n_nc,
              estimate = cfm[cf_row, 1], se = cfm[cf_row, 2], pval = cfm[cf_row, 4],
              skipped_reason = NA_character_)
    }

    map_dfr(outcomes, fit_one) %>%
        mutate(family = fam, gene = g) %>%
        left_join(summary_row, by = c("family", "gene"))
}

grp_cols <- c(A = "#E64B35", B = "#4DBBD5")

run_family_design <- function(outcomes_lm, outcomes_bin, covars, out_dir, outcome_label, x_lab,
                              exclude_var = NULL, exclude_value = "Yes", exclude_for = NULL) {

    outcomes_all <- c(outcomes_lm, outcomes_bin)

    # ── Section 2: requested families ──────────────────────────────────────
    req_fam_genes <- expand_grid(family = requested_families$family, gene = cg)
    res_requested <- map2_dfr(req_fam_genes$family, req_fam_genes$gene,
                              ~ fit_family_gene(.x, .y, outcomes_all, covars, outcomes_bin,
                                               exclude_var, exclude_value, exclude_for)) %>%
        left_join(requested_families, by = "family")

    write.csv2(res_requested, file.path(out_dir, "requested_family_gene_models.csv"), row.names = FALSE)

    cat(sprintf("\n== [%s] Requested families: per-gene presence/absence (fitted models only) ==\n", outcome_label))
    print(as.data.frame(res_requested %>%
        filter(!is.na(estimate)) %>%
        arrange(group_label, gene, outcome) %>%
        select(group_label, gene, outcome, n, n_species_fit, n_carrier_fit, n_noncarrier_fit,
               estimate, pval)))

    n_fitted <- sum(!is.na(res_requested$estimate))
    n_total  <- nrow(res_requested)
    cat(sprintf("\n[%s] %d / %d requested (family x gene x outcome) models fit (rest skipped: below floor or gene aliased with species)\n",
                outcome_label, n_fitted, n_total))

    if (n_fitted > 0) {
        res_fitted_lm <- res_requested %>% filter(!is.na(estimate), outcome %in% outcomes_lm) %>%
            group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
        write.csv2(res_fitted_lm, file.path(out_dir, "requested_family_gene_models_fdr.csv"), row.names = FALSE)
        cat(sprintf("\n[%s] FDR within the requested-family fitted set (BH, per outcome):\n", outcome_label))
        print(as.data.frame(res_fitted_lm %>% arrange(pval) %>%
            select(family, gene, outcome, n, n_species_fit, estimate, pval, qval) %>% head(15)))
    }

    # ── Section 3: requested families — plots ────────────────────────────────
    # plot_family_from() is shared with Section 6 (all other eligible
    # families): it takes any data frame of fitted (family-pooled) models for
    # ONE family and draws the same forest-plot style, just parameterised by
    # the data source and output filename prefix.
    plot_family_from <- function(d, fam_lab, prefix) {
        d <- d %>% filter(outcome %in% outcomes_lm, !is.na(estimate))
        if (nrow(d) == 0) return(invisible(NULL))
        d <- d %>% mutate(row_lab = sprintf("%s (species=%d, n=%d/%d)", gene, n_species_fit, n_carrier_fit, n_noncarrier_fit))
        ord <- d %>% distinct(row_lab) %>% arrange(row_lab) %>% pull(row_lab)
        d <- d %>% mutate(row_lab = factor(row_lab, levels = rev(ord)),
                          lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                          sig = if_else(pval < 0.05, "p < 0.05", "ns"))
        p <- ggplot(d, aes(x = estimate, y = row_lab)) +
            geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
            geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, colour = "#4DBBD5") +
            geom_point(aes(shape = sig), size = 2.2, colour = "#4DBBD5") +
            { if (length(outcomes_lm) > 1) facet_wrap(~ outcome, scales = "free_x") else NULL } +
            scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
            labs(x = x_lab, y = NULL,
                 title = sprintf("%s - within-family (pooled across species) gene presence vs %s", fam_lab, outcome_label),
                 subtitle = "Each row: one gene, pooled across every species in the family, HQ bins only, species + covariates adjusted") +
            theme_Publication() +
            theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
        safe_name <- gsub("[^A-Za-z0-9_]+", "_", fam_lab)
        ggsave(file.path(out_dir, sprintf("forest_%s_%s.pdf", prefix, safe_name)), p, width = 11,
              height = max(4, 1.2 + 0.3 * n_distinct(d$row_lab)))
    }
    plot_family <- function(fam_lab) {
        plot_family_from(res_requested %>% filter(group_label == fam_lab), fam_lab, "within_family")
    }
    walk(requested_families$group_label, plot_family)

    # ── Section 4: all other eligible families — same design, every gene ─────
    eligible <- family_gene_summary %>%
        filter(n_carrier >= min_group_n, n_noncarrier >= min_group_n) %>%
        select(family, gene)
    cat(sprintf("\n[%s] (family, gene) combinations eligible overall (both groups >=%d): %d\n",
                outcome_label, min_group_n, nrow(eligible)))

    res_all <- map2_dfr(eligible$family, eligible$gene,
                        ~ fit_family_gene(.x, .y, outcomes_all, covars, outcomes_bin,
                                         exclude_var, exclude_value, exclude_for))
    write.csv2(res_all, file.path(out_dir, "all_eligible_family_gene_models.csv"), row.names = FALSE)

    res_all_lm <- res_all %>% filter(outcome %in% outcomes_lm, !is.na(estimate))
    cat(sprintf("[%s] Models fit across all eligible (family, gene) x outcomes: %d\n", outcome_label, nrow(res_all_lm)))
    cat(sprintf("[%s] Nominal p < 0.05: %d (%.1f%%, chance alone ~5%%)\n", outcome_label,
                sum(res_all_lm$pval < 0.05, na.rm = TRUE),
                100 * mean(res_all_lm$pval < 0.05, na.rm = TRUE)))

    res_all_lm <- res_all_lm %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
    write.csv2(res_all_lm, file.path(out_dir, sprintf("all_eligible_family_gene_%s_fdr.csv", tolower(outcome_label))), row.names = FALSE)

    if (length(outcomes_bin) > 0) {
        res_all_bin <- res_all %>% filter(outcome %in% outcomes_bin, !is.na(estimate)) %>%
            mutate(qval = p.adjust(pval, method = "BH"))
        write.csv2(res_all_bin, file.path(out_dir, "all_eligible_family_gene_htbpmed_fdr.csv"), row.names = FALSE)
    }

    cat(sprintf("\n[%s] Top 15 by p-value, all eligible families, continuous outcome(s):\n", outcome_label))
    print(as.data.frame(res_all_lm %>% arrange(pval) %>%
        select(family, gene, outcome, n, n_species_fit, n_carrier_fit, n_noncarrier_fit, estimate, pval, qval) %>% head(15)))

    cat(sprintf("\n[%s] FDR-significant (q < 0.05), all eligible families: %d\n", outcome_label,
                sum(res_all_lm$qval < 0.05, na.rm = TRUE)))
    print(as.data.frame(res_all_lm %>% filter(qval < 0.05) %>% arrange(qval) %>%
        select(family, gene, outcome, n, n_species_fit, n_carrier_fit, n_noncarrier_fit, estimate, pval, qval)))

    # ── Section 5: all other eligible families — plots, one per gene ────────
    plot_gene <- function(g) {
        d <- res_all %>% filter(gene == g, outcome %in% outcomes_lm, !is.na(estimate))
        if (nrow(d) == 0) return(invisible(NULL))
        d <- d %>% mutate(row_lab = sprintf("%s (species=%d, n=%d/%d)", family, n_species_fit, n_carrier_fit, n_noncarrier_fit))
        ord_basis <- if (length(outcomes_lm) > 1 && "SBP" %in% outcomes_lm) d %>% filter(outcome == "SBP") else
            d %>% group_by(row_lab) %>% slice(1) %>% ungroup()
        if (nrow(ord_basis) == 0) ord_basis <- d %>% group_by(row_lab) %>% slice(1) %>% ungroup()
        ord <- ord_basis %>% distinct(row_lab, estimate) %>% arrange(estimate) %>% pull(row_lab)
        ord <- union(ord, unique(d$row_lab))
        d <- d %>% mutate(row_lab = factor(row_lab, levels = ord),
                          lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
                          sig = if_else(pval < 0.05, "p < 0.05", "ns"))
        p <- ggplot(d, aes(x = estimate, y = row_lab)) +
            geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
            geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, colour = "#E64B35") +
            geom_point(aes(shape = sig), size = 2.2, colour = "#E64B35") +
            { if (length(outcomes_lm) > 1) facet_wrap(~ outcome, scales = "free_x") else NULL } +
            scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
            labs(x = x_lab, y = NULL,
                 title = sprintf("Gene: %s - within-family presence vs %s, all eligible families", g, outcome_label),
                 subtitle = "Each row: one family where this gene is tested, pooled across its species, HQ bins only, species + covariates adjusted") +
            theme_Publication() +
            theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
        ggsave(file.path(out_dir, sprintf("forest_all_families_gene_%s.pdf", g)), p, width = 11,
              height = max(4, 1.2 + 0.3 * n_distinct(d$row_lab)))
    }
    walk(cg, plot_gene)

    # ── Section 6: all other eligible families — one forest plot PER FAMILY ──
    # Same plot style as Section 3 (one panel per family, rows = genes), but
    # for EVERY family in res_all, not just the 3 requested ones — this is
    # the direct answer to "do this with the other families too": a
    # within-family (species-pooled) forest plot for each family that had at
    # least one fitted gene model, not just a per-gene summary across
    # families (Section 5).
    other_families <- setdiff(unique(res_all$family), requested_families$family)
    cat(sprintf("\n[%s] Other eligible families beyond the 3 requested (own forest plot each): %d\n",
                outcome_label, length(other_families)))
    walk(other_families, function(fam) {
        plot_family_from(res_all %>% filter(family == fam), fam, "all_families")
    })

    cat(sprintf("\n[%s] Done. Outputs in %s\n", outcome_label, out_dir))
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN: BP (same covariates/outcomes as 17_within_species_genecontent_bp.R).
# Participants on antihypertensive medication are EXCLUDED from the
# continuous BP models (SBP/DBP/MAP) — their measured BP is a treated value,
# not the BP the gene/species contrast is trying to explain. HT_BPMed itself
# (medication yes/no) keeps everyone, since excluding AntiHT=="Yes" from that
# outcome would remove all the cases.
# ══════════════════════════════════════════════════════════════════════════════
run_family_design(
    outcomes_lm  = c("SBP", "DBP", "MAP"),
    outcomes_bin = c("HT_BPMed"),
    covars       = c("Age", "Sex"),
    out_dir      = out_dir_bp,
    outcome_label = "BP",
    x_lab        = "mmHg (or logOR for HT_BPMed), carriers vs non-carriers, pooled within family",
    exclude_var   = "AntiHT",
    exclude_value = "Yes",
    exclude_for   = c("SBP", "DBP", "MAP")
)

# ══════════════════════════════════════════════════════════════════════════════
# RUN: HbA1c. Participants on metformin are EXCLUDED rather than adjusted
# for: metformin is prescribed specifically to lower HbA1c, so a metformin
# user's HbA1c reflects treatment as much as (or more than) the gut
# microbiome contrast being tested. Metformin is dropped from the covariate
# list accordingly (it would be constant == "No" after exclusion).
# ══════════════════════════════════════════════════════════════════════════════
run_family_design(
    outcomes_lm  = c("HbA1c"),
    outcomes_bin = character(0),
    covars       = c("Age", "Sex", "BMI"),
    out_dir      = out_dir_hba1c,
    outcome_label = "HbA1c",
    x_lab        = "mmol/mol HbA1c, carriers vs non-carriers, pooled within family",
    exclude_var   = "Metformin",
    exclude_value = "Yes",
    exclude_for   = c("HbA1c")
)

cat("\nAll done.\n")
cat("BP outputs:    ", out_dir_bp, "\n")
cat("HbA1c outputs: ", out_dir_hba1c, "\n")
cat("requested_family_gene_models.csv is the direct answer for the 3 requested\n")
cat("families (Desulfovibrionaceae, Lactobacillaceae, Bacteroidaceae), pooling\n")
cat("EVERY species GTDB assigns to that family in this assembly, not just the\n")
cat("originally named species. all_eligible_family_gene_models.csv / _fdr.csv\n")
cat("extend the same design to every other family with enough pooled carriers\n")
cat("and non-carriers of some gene, and forest_all_families_<family>.pdf gives\n")
cat("each of those other families its own forest plot, same layout as the 3\n")
cat("requested families' forest_within_family_<family>.pdf. skipped_reason\n")
cat("flags (family, gene) rows where the gene term could not be estimated\n")
cat("(below floor, or aliased with the species covariate because one species\n")
cat("was 100%/0% carrier).\n")
