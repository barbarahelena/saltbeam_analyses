# HELIUS — effect of BP-lowering drug CLASSES on osmoadaptation gene content
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Every script so far in this folder asks "does an osmoadaptation gene (or a
# taxon's richness in them) predict BP". This script turns the arrow around:
# does being ON a given class of BP-lowering drug predict a participant's gut
# community carrying MORE or FEWER osmoadaptation genes? Motivation: several
# antihypertensive classes plausibly act on the gut en route to their
# systemic effect —
#   Diuretics    change luminal/serum electrolyte and volume status directly,
#                the same osmotic axis these genes respond to
#   RAASi (ACEi/ARB) lower angiotensin II, which has direct gut-epithelial and
#                motility effects independent of its vascular action
#   CalciumAnt   relax smooth muscle broadly, including gut motility, which
#                changes transit time and therefore which strains persist
#   BetaBlocker  slow gut motility via sympathetic tone, same transit-time
#                mechanism as CCBs but a different autonomic route
# A null result is uninformative here in a way it wasn't for the gene -> BP
# direction: drug class is not randomised, so an association could reflect
# the drug, the hypertension (or renal/cardiac disease) that got someone
# prescribed it, or both — CONFOUNDING BY INDICATION, not addressed by this
# design. Only age, sex and n_bins are adjusted for. BMI and renal function
# (creatinine) are deliberately NOT adjusted for: both are often THE REASON
# someone is prescribed a particular class (RAASi for proteinuric kidney
# disease, diuretics/CCBs preferentially in obesity), so they sit on the
# causal path from indication to drug choice, not upstream of it as true
# confounders — adjusting for them risks conditioning on a collider/mediator
# and biasing the estimate, not cleaning it up. EACH DRUG CLASS (and AntiHT)
# IS FIT IN ITS OWN SEPARATE MODEL, not mutually adjusted for the other
# classes. Two reasons. First, confounding by indication already makes a
# single class's coefficient hard to interpret causally; adjusting for
# co-prescribed classes doesn't fix that; it just adds collinear, similarly
# indication-confounded terms to the same model. Second, AntiHT ("on any
# antihypertensive") turned out to be almost perfectly collinear with "on at
# least one of the four classes" (discordant for only 2 of ~3500
# participants) — in a joint model AntiHT's coefficient was being fit on
# that residual handful of discordant people, which is why it could even
# flip sign between the joint and separate models. Fitting every exposure on
# its own, each against the full eligible sample, avoids both problems: a
# class's estimate is the simple drug-vs-no-drug contrast for that class,
# nothing more, and is directly comparable across classes because the
# adjustment set (Age, Sex, n_bins) is identical for all five.
#
# EXPOSURE: four non-exclusive BP-drug classes from helius_clinical()
# (Diuretics, CalciumAnt, BetaBlocker, RAASi — all "No/Yes" at baseline,
# ~10-466 users each) plus AntiHT (any antihypertensive) as a fifth, coarser
# exposure for comparison — each fit in its own separate model (see above).
#
# OUTCOME, two levels, both community-wide (not within one species/family —
# a drug acts on the whole gut, not one taxon, so there is no "within taxon"
# contrast to hold fixed the way there was for the gene -> BP direction):
#   (a) community osmo-richness score — depth-weighted mean count of
#       osmoadaptation gene families across a participant's HQ bins, exactly
#       sample_exp$osmo_weighted from 4_osmorich_depth_bp.R Section 2
#   (b) per-gene community carriage — for each of the 29 core genes, does
#       AT LEAST ONE of the participant's HQ bins carry it (binary), modelled
#       separately per gene with logistic regression, FDR per drug class
#       across the 29 genes
#
# Model, fit once per exposure (AntiHT, Diuretics, CalciumAnt, BetaBlocker,
# RAASi in turn): outcome ~ drug_class + Age + Sex + n_bins
# (lm for the richness score, Firth penalized logistic regression — logistf —
# for per-gene carriage, chosen because several genes have too few carriers
# for a plain glm to fit reliably even in this simpler single-exposure model).
#
# Section 1: Per-bin osmo-richness and per-sample community exposures
# Section 2: Community osmo-richness score vs drug class
# Section 3: Plots for Section 2
# Section 4: Per-gene community carriage vs drug class (29 genes x 5 exposures)
# Section 5: Plots for Section 4 — one forest plot per drug class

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
out_dir <- cohort_out("results/1_helius/3_osmorich/bp_drugs_genecontent")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars      <- c("Age", "Sex")
tech_covar  <- "n_bins"
drug_classes <- c("Diuretics", "CalciumAnt", "BetaBlocker", "RAASi")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PER-BIN OSMO-RICHNESS AND PER-SAMPLE COMMUNITY EXPOSURES
# ══════════════════════════════════════════════════════════════════════════════
# Identical construction to 4_osmorich_depth_bp.R Sections 1-2: per-bin
# osmo-richness from the core panel, depth-weighted to a per-sample score.

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq))

gene_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value")

panel <- report_panel(unique(gene_long$gene))
cg    <- core_genes(unique(gene_long$gene))
cat(sprintf("Core osmoadaptation gene panel: %d genes\n", length(cg)))

bin_rich <- gene_long %>%
    mutate(present = value > 0) %>%
    group_by(bin_id) %>%
    summarise(osmo_rich = sum(present & gene %in% panel$core), .groups = "drop")

gene_presence_bin <- gene_long %>%
    filter(gene %in% cg) %>%
    transmute(bin_id, gene, present = value > 0)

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
    filter(!is.na(genus), genus != "")

cat(sprintf("MIMAG-HQ classified bin x sample rows: %d | samples: %d\n",
            nrow(bins), n_distinct(bins$sampleID)))

sample_exp <- bins %>%
    group_by(sampleID) %>%
    summarise(n_bins        = n(),
              osmo_weighted = if (sum(depth) > 0) sum(depth * osmo_rich) / sum(depth) else NA_real_,
              .groups = "drop") %>%
    filter(!is.na(osmo_weighted))

# Per-sample, per-gene community carriage: TRUE if ANY HQ bin present in that
# sample's community carries the gene (presence is a per-bin genomic trait,
# not depth-dependent, so this is a simple any() over the sample's bins, not
# a depth-weighted quantity).
sample_gene_carriage <- bins %>%
    distinct(sampleID, bin_id) %>%
    inner_join(gene_presence_bin, by = "bin_id", relationship = "many-to-many") %>%
    filter(present) %>%
    distinct(sampleID, gene) %>%
    mutate(present = TRUE)

cat(sprintf("Samples with community exposures: %d\n", nrow(sample_exp)))

clin <- helius_clinical() %>%
    filter(timepoint == "baseline")

df <- clin %>% inner_join(sample_exp, by = "sampleID")
cat(sprintf("Baseline participants with community gene exposures: %d\n", nrow(df)))

cat("\nDrug class use among these participants:\n")
for (v in c("AntiHT", drug_classes)) {
    tb <- table(df[[v]], useNA = "ifany")
    cat(sprintf("  %-12s %s\n", v, paste(names(tb), tb, sep = "=", collapse = ", ")))
}

# Monotherapy restriction: how many of the 4 classes a participant is on, and
# for each class, the subset who are either on NO class at all or on THAT
# class and no other. A user on 2+ classes co-mingles their effects in any
# single-exposure model above (e.g. a RAASi+diuretic user contributes to the
# diuretic estimate and the RAASi estimate equally, so a true diuretic effect
# can leak into the RAASi coefficient via the people who take both). This
# restriction is a cleaner, if smaller-n, contrast: untreated vs monotherapy
# on exactly one named class, so a class's coefficient cannot be diluted or
# inflated by co-prescription with another class in the model.
df <- df %>% mutate(n_classes = rowSums(across(all_of(drug_classes), ~ . == "Yes")))
cat("\nNumber of the 4 classes used, among these participants:\n")
print(table(df$n_classes, useNA = "ifany"))

# Floor on monotherapy group size: with as few as 2 monotherapy users
# (Diuretics), a model still FITS (lm never refuses) but the coefficient is
# just the contrast of 2 people against the untreated group — not a stable
# estimate of anything. mono_min_n flags, rather than silently reports,
# classes whose monotherapy group is too small to be informative; those
# classes are excluded from the monotherapy results/plots and listed in the
# log instead.
mono_min_n <- 10
mono_classes <- drug_classes[vapply(drug_classes, function(cls)
    sum(df$n_classes == 1 & df[[cls]] == "Yes"), integer(1)) >= mono_min_n]
mono_excluded <- setdiff(drug_classes, mono_classes)

mono_data <- function(cls) {
    df %>% filter(n_classes == 0 | (n_classes == 1 & .data[[cls]] == "Yes"))
}
cat("\nMonotherapy-vs-untreated sample sizes:\n")
for (cls in drug_classes) {
    dd <- mono_data(cls)
    cat(sprintf("  %-12s n=%d (untreated=%d, monotherapy=%d)\n", cls, nrow(dd),
                sum(dd$n_classes == 0), sum(dd[[cls]] == "Yes")))
}
if (length(mono_excluded) > 0) {
    cat(sprintf("\nExcluded from monotherapy analyses (< %d monotherapy users): %s\n",
                mono_min_n, paste(mono_excluded, collapse = ", ")))
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: COMMUNITY OSMO-RICHNESS SCORE VS DRUG CLASS
# ══════════════════════════════════════════════════════════════════════════════

fit_richness <- function(exposure_var, data = df) {
    need_cols <- c("osmo_weighted", exposure_var, covars, tech_covar)
    dd <- data %>% filter(if_all(all_of(need_cols), ~ !is.na(.)))
    fm <- as.formula(paste("osmo_weighted ~", paste(c(exposure_var, covars, tech_covar), collapse = " + ")))
    mod <- try(lm(fm, data = dd), silent = TRUE)
    cf_row <- paste0(exposure_var, "Yes")
    if (inherits(mod, "try-error") || !cf_row %in% rownames(summary(mod)$coefficients)) {
        return(tibble(exposure = exposure_var, n = nrow(dd),
                      estimate = NA_real_, se = NA_real_, pval = NA_real_))
    }
    cf <- summary(mod)$coefficients
    tibble(exposure = exposure_var, n = nobs(mod),
          estimate = cf[cf_row, 1], se = cf[cf_row, 2], pval = cf[cf_row, 4])
}

res_richness <- map_dfr(c("AntiHT", drug_classes), fit_richness) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    arrange(pval)

write.csv2(res_richness, file.path(out_dir, "community_richness_vs_drug_class.csv"), row.names = FALSE)

cat("\n== Community osmo-richness score vs BP-drug class ==\n")
print(as.data.frame(res_richness))

# Monotherapy-vs-untreated version: each class with enough monotherapy users
# (mono_classes, see above), restricted to participants on no class or
# exactly that one class (see mono_data() above). AntiHT has no monotherapy
# analogue (it is the union of the 4 classes), so it is not repeated here.
res_richness_mono <- map_dfr(mono_classes, function(cls) fit_richness(cls, data = mono_data(cls))) %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    arrange(pval)

write.csv2(res_richness_mono, file.path(out_dir, "community_richness_vs_drug_class_monotherapy.csv"), row.names = FALSE)

cat("\n== Community osmo-richness score vs BP-drug class, MONOTHERAPY vs untreated ==\n")
print(as.data.frame(res_richness_mono))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: PLOTS FOR SECTION 2
# ══════════════════════════════════════════════════════════════════════════════

plot_richness <- function(res, file, subtitle) {
    p <- res %>%
        mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
               sig = if_else(pval < 0.05, "p < 0.05", "ns"),
               exposure = fct_reorder(exposure, estimate)) %>%
        ggplot(aes(x = estimate, y = exposure)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5, colour = "#4DBBD5") +
        geom_point(aes(shape = sig), size = 3, colour = "#4DBBD5") +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "Extra osmoadaptation gene families carried, drug users vs non-users",
             y = NULL,
             title = "BP-lowering drug class vs community osmoadaptation gene richness",
             subtitle = subtitle) +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
    ggsave(file.path(out_dir, file), p, width = 9, height = 4.5)
}

plot_richness(res_richness, "community_richness_forest.pdf",
             sprintf("Each exposure fit in its own separate model, adjusted for age/sex/n_bins only (n = %d)",
                     max(res_richness$n)))
plot_richness(res_richness_mono, "community_richness_forest_monotherapy.pdf",
             "Monotherapy on that class vs untreated (participants on 2+ classes excluded), adjusted for age/sex/n_bins only")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: PER-GENE COMMUNITY CARRIAGE VS DRUG CLASS
# ══════════════════════════════════════════════════════════════════════════════
# For each of the 29 core genes: does the participant's community carry it at
# all (>=1 HQ bin)? Each of the 5 exposures (AntiHT + 4 classes) is fit in its
# own separate model (see header — not mutually adjusted for the other
# classes). FDR applied per exposure across the 29 genes.
#
# FIRTH PENALIZED LOGISTIC REGRESSION (logistf), not plain glm(). Several
# genes have few carriers (e.g. opuAC has only 22 of 419), and even in this
# single-exposure model (gene ~ drug_class + Age + Sex + n_bins) a rare
# gene x rare exposure combination can still be sparse enough for glm's MLE
# to behave badly (huge coefficient, huge SE) if any cell of the underlying
# 2x2 table is thin. Firth's penalized likelihood (Firth, 1993; logistf
# package) adds a small, principled bias correction (a Jeffreys-prior-
# equivalent penalty) that is the standard remedy for this small-sample/
# quasi-separation problem: coefficients stay finite and their confidence
# intervals (profile penalized likelihood, read directly from the fit
# rather than assumed normal) widen honestly with sparse data instead of
# exploding. Used for EVERY (gene, exposure) fit here, so the whole table is
# on one consistent estimator.
# carriage_below_floor is kept as a coarser pre-check (overall carriage
# <10 either side): below that, even a penalized fit has nothing useful to
# say and is not attempted.
library(logistf)

df_gene <- df %>%
    select(sampleID, all_of(c("AntiHT", drug_classes, covars, tech_covar))) %>%
    filter(if_all(everything(), ~ !is.na(.)))

fit_gene_drug <- function(g, ev, data = df_gene) {
    carriers <- sample_gene_carriage %>% filter(gene == g) %>% pull(sampleID)
    dd <- data %>% mutate(gene_present = sampleID %in% carriers)
    n_c <- sum(dd$gene_present); n_nc <- sum(!dd$gene_present)
    if (n_c < 10 || n_nc < 10) {
        return(tibble(gene = g, exposure = ev, n = nrow(dd),
                      n_carrier = n_c, n_noncarrier = n_nc, estimate = NA_real_,
                      se = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, pval = NA_real_,
                      skipped_reason = "carriage_below_floor"))
    }

    fm <- as.formula(paste("gene_present ~", paste(c(ev, covars, tech_covar), collapse = " + ")))
    mod <- try(logistf(fm, data = dd, pl = TRUE), silent = TRUE)
    cf_row <- paste0(ev, "Yes")
    if (inherits(mod, "try-error")) {
        return(tibble(gene = g, exposure = ev, n = nrow(dd),
                      n_carrier = n_c, n_noncarrier = n_nc, estimate = NA_real_,
                      se = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, pval = NA_real_,
                      skipped_reason = "model_fit_failed"))
    }
    if (!cf_row %in% names(mod$coefficients)) {
        return(tibble(gene = g, exposure = ev, n = mod$n, n_carrier = n_c,
                      n_noncarrier = n_nc, estimate = NA_real_, se = NA_real_,
                      ci_lo = NA_real_, ci_hi = NA_real_, pval = NA_real_,
                      skipped_reason = "coef_not_estimable"))
    }
    se_all <- sqrt(diag(mod$var))
    names(se_all) <- names(mod$coefficients)
    tibble(gene = g, exposure = ev, n = mod$n, n_carrier = n_c, n_noncarrier = n_nc,
          estimate = mod$coefficients[[cf_row]], se = se_all[[cf_row]],
          ci_lo = mod$ci.lower[[cf_row]], ci_hi = mod$ci.upper[[cf_row]],
          pval = mod$prob[[cf_row]], skipped_reason = NA_character_)
}

res_gene_drug <- map_dfr(c("AntiHT", drug_classes), function(ev) map_dfr(cg, fit_gene_drug, ev = ev)) %>%
    group_by(exposure) %>%
    mutate(qval = if (all(is.na(pval))) NA_real_ else p.adjust(pval, method = "BH")) %>%
    ungroup()

write.csv2(res_gene_drug, file.path(out_dir, "per_gene_carriage_vs_drug_class.csv"), row.names = FALSE)

n_fitted <- sum(!is.na(res_gene_drug$estimate))
cat(sprintf("\nPer-gene carriage vs drug class models fit: %d / %d\n", n_fitted, nrow(res_gene_drug)))

cat("\nTop 15 by p-value, per-gene carriage vs any drug class/AntiHT:\n")
print(as.data.frame(res_gene_drug %>% filter(!is.na(estimate)) %>% arrange(pval) %>%
    select(exposure, gene, n, n_carrier, n_noncarrier, estimate, pval, qval) %>% head(15)))

cat(sprintf("\nFDR-significant (q < 0.05): %d\n", sum(res_gene_drug$qval < 0.05, na.rm = TRUE)))
print(as.data.frame(res_gene_drug %>% filter(qval < 0.05) %>% arrange(exposure, qval) %>%
    select(exposure, gene, n, n_carrier, n_noncarrier, estimate, pval, qval)))

# Monotherapy-vs-untreated version of Section 4: same per-gene Firth model,
# restricted to participants on no class or exactly one class (mono_data()
# above). AntiHT has no monotherapy analogue, so only the 4 named classes.
df_gene_mono <- function(cls) {
    mono_data(cls) %>%
        select(sampleID, all_of(c(cls, covars, tech_covar))) %>%
        filter(if_all(everything(), ~ !is.na(.)))
}

res_gene_drug_mono <- map_dfr(mono_classes, function(cls) {
    dd <- df_gene_mono(cls)
    map_dfr(cg, fit_gene_drug, ev = cls, data = dd)
}) %>%
    group_by(exposure) %>%
    mutate(qval = if (all(is.na(pval))) NA_real_ else p.adjust(pval, method = "BH")) %>%
    ungroup()

write.csv2(res_gene_drug_mono, file.path(out_dir, "per_gene_carriage_vs_drug_class_monotherapy.csv"), row.names = FALSE)

n_fitted_mono <- sum(!is.na(res_gene_drug_mono$estimate))
cat(sprintf("\nPer-gene carriage vs drug class models fit, MONOTHERAPY vs untreated: %d / %d\n",
            n_fitted_mono, nrow(res_gene_drug_mono)))

cat("\nTop 15 by p-value, per-gene carriage, monotherapy vs untreated:\n")
print(as.data.frame(res_gene_drug_mono %>% filter(!is.na(estimate)) %>% arrange(pval) %>%
    select(exposure, gene, n, n_carrier, n_noncarrier, estimate, pval, qval) %>% head(15)))

cat(sprintf("\nFDR-significant (q < 0.05), monotherapy vs untreated: %d\n",
            sum(res_gene_drug_mono$qval < 0.05, na.rm = TRUE)))
print(as.data.frame(res_gene_drug_mono %>% filter(qval < 0.05) %>% arrange(exposure, qval) %>%
    select(exposure, gene, n, n_carrier, n_noncarrier, estimate, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5: PLOTS FOR SECTION 4 — ONE FOREST PLOT PER DRUG CLASS
# ══════════════════════════════════════════════════════════════════════════════

plot_drug <- function(ev, res, file_suffix, subtitle) {
    d <- res %>% filter(exposure == ev, !is.na(estimate))
    if (nrow(d) == 0) return(invisible(NULL))
    d <- d %>% mutate(row_lab = sprintf("%s (n=%d/%d)", gene, n_carrier, n_noncarrier),
                      row_lab = fct_reorder(row_lab, estimate),
                      lo = ci_lo, hi = ci_hi,
                      sig = if_else(pval < 0.05, "p < 0.05", "ns"))
    p <- ggplot(d, aes(x = estimate, y = row_lab)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4, colour = "#E64B35") +
        geom_point(aes(shape = sig), size = 2.2, colour = "#E64B35") +
        scale_shape_manual(values = c("p < 0.05" = 16, "ns" = 1), name = NULL) +
        labs(x = "logOR of community carriage, users vs non-users",
             y = NULL,
             title = sprintf("%s vs per-gene community carriage, all core genes", ev),
             subtitle = subtitle) +
        theme_Publication() +
        theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.55)))
    ggsave(file.path(out_dir, sprintf("forest_gene_carriage_%s%s.pdf", ev, file_suffix)), p, width = 9,
          height = max(4, 1.2 + 0.3 * n_distinct(d$row_lab)))
}

walk(c("AntiHT", drug_classes), plot_drug, res = res_gene_drug, file_suffix = "",
    subtitle = "Each row: one osmoadaptation gene, its own model adjusted for age/sex/n_bins only")
walk(mono_classes, plot_drug, res = res_gene_drug_mono, file_suffix = "_monotherapy",
    subtitle = "Monotherapy on this class vs untreated (2+ classes excluded), adjusted for age/sex/n_bins only")

cat("\nDone. Outputs in", out_dir, "\n")
cat("community_richness_vs_drug_class.csv / _forest.pdf: does a drug class\n")
cat("predict a participant's OVERALL community osmo-richness score.\n")
cat("per_gene_carriage_vs_drug_class.csv / forest_gene_carriage_<class>.pdf:\n")
cat("same question, broken down to whether each of the 29 core genes is\n")
cat("carried by ANY of the participant's HQ bins. CONFOUNDING BY INDICATION\n")
cat("is not addressed by this design (see header) — a finding here motivates\n")
cat("a mechanistic follow-up, it does not establish the drug causes the change.\n")
cat("*_monotherapy.csv / *_monotherapy.pdf: the same two analyses restricted to\n")
cat("participants on no class or exactly one class, so a class's estimate is\n")
cat("never diluted or inflated by co-prescription with another class. Smaller\n")
cat("n than the all-comers version above (see 'Monotherapy-vs-untreated sample\n")
cat("sizes' in the log), and AntiHT is not repeated here (no monotherapy\n")
cat("analogue — it is the union of the 4 classes).\n")
