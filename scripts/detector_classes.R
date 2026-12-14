# Shared detector-quality classification for the ANNOTATION layer
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Every annotation-layer script sources this file instead of redefining the
# rule — the same deliberate departure from "every script stands alone" that
# scripts/1_helius/3_osmorich/gene_panel.R makes, for the same reason: a
# detector rule that drifted between scripts would change results silently.
#
# WHY THIS REPLACES THE OLD F1 GATE
# The old rule dropped families with F1 < 0.6 in the per-read method summary.
# That file benchmarks osmotool PROFILE: HMMs run on ORFs called from simulated
# 150 bp reads. A read fragment cannot reach a full-length GA bit score, so its
# recall is low for reasons that say nothing about annotate (murB: 0.585 per
# read, 1.000 on full-length proteins at GA). The annotation layer scores whole
# Prodigal proteins, and its scale-matched benchmark is the refdb cutoff
# manifest read below. The read scale has its own rule now, in
# scripts/profile_detectors.R, on v9's own read benchmark.
#
# REFDB VERSION, PER COHORT. The manifest has to match the release that built
# the counts. HELIUS's annotate_gene_counts.tsv is still refdb v9 (default
# below). SALT-3 and BEAM were re-annotated with refdb v11 on 2026-12-06
# (annotate_unit_*.tsv); trial scripts call use_annotate_refdb("v11") and read
# with read_annotate_units(), which keeps only the 31 units v11's annotation
# report levels report (data/refdb_v11_annotate_report_levels.tsv) — 30 genes
# and opu_permease (opuAB + opuBB + opuCB as one unit, since v11 cannot tell
# those permeases apart on full proteins either). A group unit has no manifest
# row; detector_table() gives it class "paralog_group".
#
# The v9 history: the manifest here was v9 (copied from the release at
# osmo_refdb/releases/v9/hmms/cutoff_manifest.tsv). Reading a v8 manifest
# against v9 counts silently mislabels families: v9 moved cutoffs and greatly
# enlarged the paralog negative sets, so ktrB went 4.0% -> 52.5% and opuCA
# 32.9% -> 4.3% on the same 12965 bins. The manifest must track the refdb that
# produced the counts.
#
# The profiling layer is on v9 too, as of the 2026-11-13 profile run. The two
# layers answer different questions on different units — presence per bin here,
# RPM per sample there — so a family's class is not the same in both: ectA and
# ectC are clean in both, trkA is clean here and cascade-dependent at read
# scale. Never carry a class across. See scripts/profile_detectors.R.
#
# mrpA_mrpB_fused has no row in the v9 manifest, so it is uncalibrated: its
# detector_class comes back NA with a warning, and a zero for it carries no
# weight on its own.
#
# WHY NOT GATE ON f1_at_cutoff EITHER
# F1 bundles precision with recall, and precision depends on how many positives
# and negatives happened to be sampled into the calibration set (opuBA: 22 vs
# 35). That ratio is an artefact of set construction, not of how often the
# family or its paralogs occur in real genomes, so f1_at_cutoff is not
# comparable across families. The two prevalence-independent facts are whether
# any true positive falls below the cutoff and whether any curated negative
# clears it. Both come straight from the manifest's score extremes:
#
#   cutoff_bits <= min_positive_score  ->  recall at cutoff = 1
#   cutoff_bits >  max_negative_score  ->  precision at cutoff = 1
#
# With one side pinned to 1, F1 = 2PR/(P+R) inverts to F1/(2 - F1) for the
# other, so both are reported separately instead of bundled.
#
# When neither side is pinned, F1 cannot be decomposed — but it still bounds
# both. F1 is the harmonic mean, so 1/P + 1/R = 2/F1, and since R <= 1 gives
# 1/R >= 1, we get P >= F1/(2 - F1), and symmetrically for R. So
#
#   min_pr_bound = f1_at_cutoff / (2 - f1_at_cutoff)
#
# is a worst-case floor on BOTH precision and recall for every family, and it
# coincides with the exact value for whichever side is not pinned to 1. That
# makes the overlapping families interpretable by magnitude instead of merely
# flagged: trkA floors at 0.944, opuAC at 0.162, and those are different
# situations even though both land in the same class.
#
# DIRECTION MATTERS, AND IT IS THE WHOLE POINT
# A presence claim ("this family occurs in X% of genomes") is corrupted by
# negatives clearing the cutoff — paralogs scoring as the real thing. An
# absence claim ("this family is absent") is corrupted only by true positives
# falling below it. The same detector can be sound for one and useless for the
# other, so classification is reported per direction and callers declare which
# claim they are making.
#
# PREFER annotate_detector_class() TO DROPPING FAMILIES.
# The old gate silently removed 19 of 43 families, and it removed them
# asymmetrically across mechanism classes — seven of nine Opu transporters went
# while the K+ transporters stayed. Any prevalence profile built that way is
# shaped by detector quality, not by biology. Keep every family, carry its
# class, and let the reader see which direction each number can be read in.
#
# n_negative_scored == 0 IS NOT MEASURED SPECIFICITY.
# Seven families have their cutoff set ~1 bit under their lowest true positive
# with no curated negatives ever scored. Their recall is 1 by construction and
# their false-positive rate is untested, not zero. They are not "clean".
#
# Section 1: Manifest-derived detector classification
# Section 2: Direction-aware helpers for callers

library(tidyverse)

detector_manifest_paths <- c(v9  = "data/refdb_v9_cutoff_manifest.tsv",
                             v11 = "data/refdb_v11_cutoff_manifest.tsv")
annotate_levels_paths   <- c(v11 = "data/refdb_v11_annotate_report_levels.tsv")

# Default: v9, for the HELIUS annotation layer. Every helper below takes
# `path = detector_manifest_path`, so switching the global switches them all.
detector_manifest_path <- detector_manifest_paths[["v9"]]
annotate_refdb_version <- "v9"

use_annotate_refdb <- function(version) {
    stopifnot(version %in% names(detector_manifest_paths))
    assign("detector_manifest_path", detector_manifest_paths[[version]], envir = globalenv())
    assign("annotate_refdb_version", version, envir = globalenv())
    cat(sprintf("Annotation detector manifest: refdb %s (%s)\n",
                version, detector_manifest_paths[[version]]))
    invisible(version)
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 1: Manifest-derived detector classification
# ══════════════════════════════════════════════════════════════════════════════

# One row per family, with the two prevalence-independent flags, the decomposed
# operating characteristics where F1 permits, and a direction-aware class.
detector_table <- function(path = detector_manifest_path) {
    groups <- tibble(family = character(), members = character())
    lv_path <- annotate_levels_paths[names(detector_manifest_paths)[detector_manifest_paths == path]]
    if (length(lv_path) == 1 && !is.na(lv_path)) {
        groups <- read_tsv(lv_path, comment = "#", show_col_types = FALSE) %>%
            filter(report_level == "group") %>%
            transmute(family = unit, members)
    }
    read_tsv(path, show_col_types = FALSE) %>%
        mutate(
            # Were curated negatives (paralogs) ever scored for this family?
            specificity_tested = n_negative_scored > 0,

            # No true positive falls below the cutoff -> recall at cutoff = 1.
            recall_complete = cutoff_bits <= min_positive_score,

            # At least one curated negative clears the cutoff -> false
            # presence is possible. Untested families are NOT counted clean.
            negatives_pass = specificity_tested & cutoff_bits <= max_negative_score,

            # Worst-case floor on both precision and recall; exact for
            # whichever side is not pinned to 1. Always computable.
            min_pr_bound = f1_at_cutoff / (2 - f1_at_cutoff),

            recall_at_cutoff = case_when(
                recall_complete                      ~ 1,
                specificity_tested & !negatives_pass ~ f1_at_cutoff / (2 - f1_at_cutoff),
                TRUE                                 ~ NA_real_
            ),
            precision_at_cutoff = case_when(
                !specificity_tested ~ NA_real_,
                !negatives_pass     ~ 1,
                recall_complete     ~ f1_at_cutoff / (2 - f1_at_cutoff),
                TRUE                ~ NA_real_
            ),

            # clean                -> trust presence and absence
            # absence_safe         -> recall 1, but paralogs inflate presence
            # presence_safe        -> no negatives clear cutoff, but recall < 1
            # neither              -> both directions compromised
            # specificity_untested -> recall 1, false-positive rate unmeasured
            detector_class = case_when(
                !specificity_tested                ~ "specificity_untested",
                recall_complete & !negatives_pass  ~ "clean",
                recall_complete &  negatives_pass  ~ "absence_safe",
                !recall_complete & !negatives_pass ~ "presence_safe",
                TRUE                               ~ "neither"
            ),

            # How a prevalence number for this family should be read.
            prevalence_bias = case_when(
                detector_class == "clean"                ~ "unbiased",
                detector_class == "absence_safe"         ~ "upper bound (paralogs inflate)",
                detector_class == "presence_safe"        ~ "lower bound (misses true carriers)",
                detector_class == "specificity_untested" ~ "unknown (specificity never tested)",
                TRUE                                     ~ "uninterpretable in either direction"
            )
        ) %>%
        select(family, cutoff_bits, status, f1_at_cutoff,
               n_positive_scored, n_negative_scored,
               min_positive_score, max_negative_score,
               specificity_tested, recall_complete, negatives_pass,
               min_pr_bound, recall_at_cutoff, precision_at_cutoff,
               detector_class, prevalence_bias) %>%
        # A group unit is present when any member is: its paralog confusion
        # is inside the unit by construction, so it is reported as a group.
        bind_rows(groups %>% transmute(family, detector_class = "paralog_group",
                                       prevalence_bias = paste("group-level:", members)))
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 2: Direction-aware helpers for callers
# ══════════════════════════════════════════════════════════════════════════════

# Attach the detector classification to any gene-level table. This is the
# default way to use this file: nothing is dropped, every number carries the
# direction it can be read in. `gene_col` names the family column in `df`.
annotate_detector_class <- function(df, gene_col = "gene",
                                    path = detector_manifest_path) {
    d <- detector_table(path) %>%
        select(family, detector_class, prevalence_bias, min_pr_bound,
               recall_at_cutoff, precision_at_cutoff, cutoff_bits)
    out <- df %>% left_join(d, by = setNames("family", gene_col))
    missing <- setdiff(unique(df[[gene_col]]), d$family)
    if (length(missing) > 0) {
        warning(sprintf("Not in the cutoff manifest, detector class NA: %s",
                        paste(missing, collapse = ", ")))
    }
    out
}

# One-line stdout summary of the panel's detector composition, for script logs.
report_detector_classes <- function(genes = NULL, path = detector_manifest_path) {
    d <- detector_table(path)
    if (!is.null(genes)) d <- d %>% filter(family %in% genes)
    cls <- table(d$detector_class)
    cat(sprintf("Detector classes (annotate scale, %d families): %s\n",
                nrow(d),
                paste(sprintf("%s=%d", names(cls), as.integer(cls)), collapse = ", ")))
    not_pres <- intersect(d$family, genes_unusable_for("presence", path))
    cat(sprintf("  presence is an upper bound for %d/%d: %s\n",
                length(not_pres), nrow(d), paste(sort(not_pres), collapse = ", ")))
    invisible(d)
}

# Families that cannot support a claim in the stated direction. Use this only
# in scripts that make ONE directional claim; for descriptive tables use
# annotate_detector_class() instead and keep every family.
#   "presence" — needs no curated negative clearing the cutoff, and specificity
#                to have actually been tested
#   "absence"  — needs no true positive falling below the cutoff
genes_unusable_for <- function(direction, path = detector_manifest_path) {
    stopifnot(direction %in% c("presence", "absence"))
    d <- detector_table(path)
    if (direction == "presence") {
        d %>% filter(negatives_pass | !specificity_tested) %>% pull(family)
    } else {
        d %>% filter(!recall_complete) %>% pull(family)
    }
}

# Per-genome detection sensitivity for an absence claim. Recall at the cutoff
# is a per-protein quantity; a family is also missed when the gene was not
# assembled into the bin at all. `completeness` is CheckM2 completeness as a
# fraction. Returns the probability a family present in the true genome is
# detected in the bin.
#
# Deliberately conservative for multi-gene pathways: assembly failure is
# correlated across operon-adjacent genes, so callers should use the
# single-gene value, not one compounded across family members.
per_genome_sensitivity <- function(gene, completeness,
                                   path = detector_manifest_path) {
    d <- detector_table(path) %>% filter(family %in% gene)
    if (nrow(d) == 0) stop(sprintf("Not in the cutoff manifest: %s", gene))
    # Where recall is not exactly derivable, fall back to min_pr_bound. That
    # floors recall, which LOOSENS any absence bound built on it — the safe
    # direction for a claim that something is not there.
    r <- coalesce(d$recall_at_cutoff, d$min_pr_bound)
    r * completeness
}

# 95% upper bound on true prevalence when a family was observed in ZERO of
# `n_surveyed` independent genomes, given per-genome sensitivity `sens`.
# Solves (1 - sens * p)^n = 0.05 for p.
#
# `n_surveyed` must be the number of INDEPENDENT genomes, not the number of
# bins: bins re-sample abundant taxa across participants, so the effective n is
# the count of distinct species (1215 in the HELIUS HQ set), not 12965.
zero_observation_upper_bound <- function(n_surveyed, sens, alpha = 0.05) {
    (1 - alpha^(1 / n_surveyed)) / sens
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 3: Reading the v11 unit-level annotation (SALT-3, BEAM, HELIUS)
# ══════════════════════════════════════════════════════════════════════════════

# Wide unit x bin matrix (first column `gene`, so callers written for
# annotate_gene_counts.tsv work unchanged), reported units only. Errors if the
# matrix and the release disagree on which units carry values.
#   value = "copies_per_kb" (same unit as the old annotate_gene_counts.tsv) or
#           "raw_count" (copies per bin)
read_annotate_units <- function(cohort = c("SALT", "BEAM", "HELIUS"),
                                value = c("copies_per_kb", "raw_count")) {
    cohort <- match.arg(cohort)
    value  <- match.arg(value)
    m <- read_tsv(sprintf("data/%s/annotate_unit_%s.tsv", cohort, value),
                  show_col_types = FALSE) %>%
        rename(gene = unit)
    reported <- read_tsv(annotate_levels_paths[["v11"]], comment = "#",
                         show_col_types = FALSE) %>%
        filter(report_level != "none") %>% pull(unit)
    has_value <- m$gene[rowSums(!is.na(select(m, -gene))) > 0]
    if (!setequal(has_value, reported)) {
        stop(sprintf("%s annotation and v11 report levels disagree. Values but not reported: %s. Reported but empty: %s",
                     cohort, paste(setdiff(has_value, reported), collapse = ", "),
                     paste(setdiff(reported, has_value), collapse = ", ")))
    }
    out <- m %>% filter(gene %in% reported)
    if (anyNA(select(out, -gene))) stop(sprintf("%s annotation: NA in a reported unit", cohort))
    out
}
