# Shared detector-quality classification for the PROFILING layer
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The read-scale counterpart to scripts/detector_classes.R. Every profiling
# script sources this file instead of redefining the rule, for the same reason:
# a gate that drifted between scripts would change results silently.
#
# SCALE. This file benchmarks osmotool PROFILE: a nucleotide gene-catalog
# lookup first, then DIAMOND blastx of the reads the catalog cannot settle,
# with an HMM second opinion on the cascaded families. Nothing here transfers
# to the annotation layer, which scores whole Prodigal proteins at the GA
# cutoff — use scripts/detector_classes.R there.
#
# REFDB VERSION. The profile matrices for all three cohorts are refdb v11
# (osmo_refdb/releases/v11, run delivered 2026-12-06). The previous v9
# matrices are in data/<cohort>/archive/. v11 decides per reporting unit
# whether a short read can call it (data/refdb_v11_profile_report_levels.tsv:
# F1 with every cross-family read counted as a false positive, >= 0.5 in
# >= 90% of 1000 bootstraps). 22 of 44 families are reported as genes; no
# family is reported as a paralog group in this release.
#
# UNIT. RPM: raw_count * 1e6 / reads processed. The run capped processing at
# 10M reads per sample, so the denominator is min(depth, 10M) — about a
# quarter of the v9 denominator, and v11 RPM sits about 4x higher than v9 for
# the same read share. Within a family across samples, the only comparison
# the profiling scripts make, a constant scale is irrelevant.
#
# STATUS. Every unit in the matrix has one:
#   reported      raw_count and RPM given; the only units the scripts use
#   catalog_only  NA in the matrix; a catalog count exists in
#                 profile_read_sources.tsv but sees only catalogued strains,
#                 so the layer does not use it (betB, mrpA, mscS, proP, proX)
#   excluded      NA in the matrix; the release says nothing about the unit
# read_profile_matrix() keeps reported units only and errors if a unit marked
# reported in the release is missing or all NA in the matrix.
#
# THE GATE. Two independent cuts:
#   attribution   the release's report level (reported units only), then the
#                 v11 cross_share cut on top: more than one read in twenty
#                 attributed to the family belongs to another panel family.
#                 On v11 no reported unit crosses it (highest mrpB 0.049,
#                 gshF 0.033), so the cut is kept as a guard for later
#                 releases and does no work now. Override with
#                 SALTBEAM_MAX_CROSS_SHARE for a sensitivity run.
#   omnipresence  scripts/omnipresent_genes.R: families carried by most bins
#                 discriminate nothing.
#
# Precision is read off the production path: the diamond_cascade benchmark
# row, which equals the diamond row for families without the cascade. v11
# measures it directly, so the realised precision of cascaded families (ectB
# 0.89, teaA 0.86, betA 0.55, trkA 0.96) is known.
#
# RECALL VARIES ALMOST TWOFOLD, SO NEVER COMPARE RPM BETWEEN FAMILIES
# Post-cascade recall runs from 0.49 (mrpG) to 0.95 (kdpA), and the clean
# detectors are the least sensitive: mrpG 0.49, mrpB 0.53, mrpF 0.54, ectB
# 0.54, mrpE 0.55, ectA 0.66. A family's RPM is its true abundance scaled by
# its own recall, so "mrpG is half as abundant as kdpA" is a statement about
# the detectors. Within one family across samples the scaling cancels.
#
# Section 1: v11 read-scale detector classification
# Section 2: Helpers for callers
# Section 3: Loading the count matrices

library(tidyverse)

# Bin-prevalence filter applied by profile_gene_gate() below, on top of the
# attribution gate.
source("scripts/omnipresent_genes.R")

# Cohort switch for the HELIUS layer (SALTBEAM_HELIUS_COHORT). Sourced here so
# every profiling script has apply_cohort() and cohort_out() available; it
# filters nothing until a script calls them.
source("scripts/helius_cohort.R")

profile_refdb_version  <- "v11"
profile_summary_path   <- "data/refdb_v11_read_summary.tsv"
profile_cascade_path   <- "data/refdb_v11_profile_cascade.tsv"
profile_levels_path    <- "data/refdb_v11_profile_report_levels.tsv"

# Reads SALTBEAM_MAX_CROSS_SHARE, defaults to 0.05.
max_cross_share <- function() {
    v <- suppressWarnings(as.numeric(Sys.getenv("SALTBEAM_MAX_CROSS_SHARE", "0.05")))
    if (is.na(v) || v < 0 || v > 1) {
        stop("SALTBEAM_MAX_CROSS_SHARE must be a number in [0, 1]")
    }
    v
}

# The release's per-unit decision. Its header lines start with '#'.
profile_report_levels <- function(levels_path = profile_levels_path) {
    read_tsv(levels_path, comment = "#", show_col_types = FALSE) %>%
        select(unit, report_level, members, catalog_reported, f1_all,
               level_support, reason, reason_detail)
}

# Units the release reports. Groups would be listed under their unit name;
# v11 has none.
profile_reported_units <- function(levels_path = profile_levels_path) {
    profile_report_levels(levels_path) %>%
        filter(report_level != "none") %>%
        pull(unit)
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 1: v11 read-scale detector classification
# ══════════════════════════════════════════════════════════════════════════════

# One row per benchmarked family. Precision, recall and cross_share come from
# the diamond_cascade rows (what profile runs); cascade_burden and the
# pre-cascade floor from the plain diamond rows.
profile_detector_table <- function(summary_path = profile_summary_path,
                                   cascade_path = profile_cascade_path,
                                   levels_path  = profile_levels_path,
                                   cut = max_cross_share()) {
    casc <- read_tsv(cascade_path, comment = "#", show_col_types = FALSE) %>%
        select(family, needs_cascade_check, hmm_short_read_threshold)
    lev <- profile_report_levels(levels_path) %>%
        select(family = unit, report_level, catalog_reported)

    s <- read_tsv(summary_path, comment = "#", show_col_types = FALSE)
    pre <- s %>%
        filter(method == "diamond") %>%
        select(family, precision_precascade = precision,
               floor_rpm_precascade = background_fp_per_million)

    s %>%
        filter(method == "diamond_cascade") %>%
        left_join(pre, by = "family") %>%
        left_join(casc, by = "family") %>%
        left_join(lev, by = "family") %>%
        mutate(
            # Share of this family's calls that belong to another panel family.
            cross_share = fp_cross / (tp + fp + fp_cross),

            cascaded = !is.na(needs_cascade_check) & needs_cascade_check == "yes",

            # Fraction of DIAMOND's own-negative calls the HMM check removes.
            cascade_burden = if_else(cascaded, 1 - precision_precascade, 0),

            # Expected RPM in a sample containing none of the family, from
            # calls on the shared random bacterial background, after the
            # cascade. Depth cancels: both this and the matrix are per million.
            floor_rpm = background_fp_per_million,

            # not_reported       -> the release gives no count (report_level none)
            # paralog_mixed      -> the number mixes families in paralog_group
            # cascade_dependent  -> attributable, level rests on the HMM check
            # clean              -> attributable, no own-negative problem
            detector_class = case_when(
                is.na(report_level) | report_level == "none" ~ "not_reported",
                cross_share >= cut                           ~ "paralog_mixed",
                cascaded                                     ~ "cascade_dependent",
                TRUE                                         ~ "clean"
            ),

            abundance_reading = case_when(
                detector_class == "not_reported" ~
                    "no count in this release",
                detector_class == "paralog_mixed" ~
                    "group-level only (co-varies with paralog_group)",
                detector_class == "cascade_dependent" ~
                    "within-family across samples; level rests on the HMM check",
                TRUE ~ "within-family across samples"
            )
        ) %>%
        select(family, report_level, tp, fp, fp_cross, precision,
               precision_precascade, precision_panel, recall, cross_share,
               cascaded, hmm_short_read_threshold, cascade_burden, floor_rpm,
               floor_rpm_precascade, hard_negative_fp_per_million,
               paralog_group, detector_class, abundance_reading)
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 2: Helpers for callers
# ══════════════════════════════════════════════════════════════════════════════

# Attach the classification to any gene-level table, dropping nothing. Families
# with no v11 benchmark row come back class "uncalibrated" with a warning.
annotate_profile_class <- function(df, gene_col = "gene",
                                   summary_path = profile_summary_path,
                                   cascade_path = profile_cascade_path) {
    d <- profile_detector_table(summary_path, cascade_path) %>%
        select(family, report_level, detector_class, abundance_reading,
               precision, precision_panel, recall, cross_share, cascade_burden,
               paralog_group, floor_rpm, floor_rpm_precascade)
    out <- df %>%
        left_join(d, by = setNames("family", gene_col)) %>%
        mutate(detector_class = replace_na(detector_class, "uncalibrated"),
               abundance_reading = replace_na(abundance_reading,
                                              "not benchmarked at read scale"))
    missing <- setdiff(unique(df[[gene_col]]), d$family)
    if (length(missing) > 0) {
        warning(sprintf("No %s read-scale benchmark row, class uncalibrated: %s",
                        profile_refdb_version, paste(sort(missing), collapse = ", ")))
    }
    out
}

# Families that cannot carry the stated use.
#   "attribution" — a per-gene association test, where a hit has to belong to
#                   that gene: drops not_reported, paralog_mixed and anything
#                   unbenchmarked
#   "level"       — a statement about absolute abundance or a comparison
#                   between families: drops everything except clean
genes_unusable_for_profile <- function(use, genes = NULL,
                                       summary_path = profile_summary_path,
                                       cascade_path = profile_cascade_path) {
    stopifnot(use %in% c("attribution", "level"))
    d <- profile_detector_table(summary_path, cascade_path)
    bad <- if (use == "attribution") {
        d$family[d$detector_class %in% c("not_reported", "paralog_mixed")]
    } else {
        d$family[d$detector_class != "clean"]
    }
    if (is.null(genes)) return(sort(bad))
    sort(union(intersect(genes, bad), setdiff(genes, d$family)))
}

# The gate the profiling scripts call. Returns `genes` minus the families that
# cannot support a per-gene association, and says on stdout what went and why.
#
# drop_omnipresent = FALSE gives the pre-filter panel for a sensitivity run.
# include_paralog_mixed = TRUE keeps paralog_mixed families in: their RPM is
# real panel-level abundance that cannot be attributed to one family, so a
# summed statistic like gene_load can use it where a per-gene test cannot.
# not_reported families are dropped either way; the matrix holds no count for
# them.
profile_gene_gate <- function(genes, use = "attribution",
                              summary_path = profile_summary_path,
                              cascade_path = profile_cascade_path,
                              drop_omnipresent = TRUE,
                              include_paralog_mixed = FALSE) {
    drop <- genes_unusable_for_profile(use, genes, summary_path, cascade_path)
    d_cls <- profile_detector_table(summary_path, cascade_path)
    if (include_paralog_mixed) {
        paralog_mixed <- d_cls$family[d_cls$detector_class == "paralog_mixed"]
        drop <- setdiff(drop, paralog_mixed)
    }
    keep <- setdiff(genes, drop)
    omni <- if (drop_omnipresent) intersect(keep, omnipresent_genes) else character(0)
    keep <- setdiff(keep, omni)
    d <- d_cls %>% filter(family %in% genes)
    cls <- table(factor(c(d$detector_class,
                          rep("uncalibrated", length(setdiff(genes, d$family))))))
    cat(sprintf("Profile detector classes (read scale, refdb %s, %d genes): %s\n",
                profile_refdb_version, length(genes),
                paste(sprintf("%s=%d", names(cls), as.integer(cls)), collapse = ", ")))
    cat(sprintf("Dropped %d for '%s'%s: %s\n",
                length(drop), use,
                if (include_paralog_mixed) " (paralog_mixed kept)" else "",
                paste(drop, collapse = ", ")))
    if (drop_omnipresent) {
        cat(sprintf("Dropped %d as omnipresent across bins: %s\n",
                    length(omni), paste(sort(omni), collapse = ", ")))
    }
    cat(sprintf("Gene panel after the detector gate: %d\n", length(keep)))
    keep
}

# One-line stdout summary, for script logs.
report_profile_detector_classes <- function(genes = NULL,
                                            summary_path = profile_summary_path,
                                            cascade_path = profile_cascade_path) {
    d <- profile_detector_table(summary_path, cascade_path)
    if (!is.null(genes)) d <- d %>% filter(family %in% genes)
    cls <- table(d$detector_class)
    cat(sprintf("Profile detector classes (read scale, refdb %s, %d families): %s\n",
                profile_refdb_version, nrow(d),
                paste(sprintf("%s=%d", names(cls), as.integer(cls)), collapse = ", ")))
    mixed <- d %>% filter(detector_class == "paralog_mixed") %>% arrange(desc(cross_share))
    if (nrow(mixed) > 0) {
        cat(sprintf("  paralog-mixed: %s\n",
                    paste(sprintf("%s %.0f%% (%s)", mixed$family, 100 * mixed$cross_share,
                                  mixed$paralog_group), collapse = ", ")))
    }
    invisible(d)
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 3: Loading the count matrices
# ══════════════════════════════════════════════════════════════════════════════

# HELIUS's profile runs name columns after the fastq basenames
# (HELIUS.Metagenome.100018.Fecal.BA.NA) where the cohort tables use the
# samplesheet sample column (HELIBA_100018). The overlap with
# clinicaldata_long.RDS is zero, so an inner_join on the raw matrix returns no
# rows and every downstream model silently fits on nothing. The samplesheets
# hold the crosswalk, since they pair both names on one line. SALT and BEAM
# were run with the samplesheet names already.
profile_sample_crosswalk <- function() {
    map_dfr(1:3, ~read_csv(sprintf("data/HELIUS/samplesheet_%d.csv", .x),
                           show_col_types = FALSE)) %>%
        transmute(sampleID = sample,
                  fastq = str_remove(basename(short_reads_1), "\\.1\\.fq\\.gz$")) %>%
        distinct()
}

# Two quantifications of the same calls, unit x sample, refdb v11:
#   rpm  raw_count * 1e6 / reads processed (profile_unit_rpm.tsv)
#   raw  read count assigned to the unit, catalog + translated
#        (profile_unit_raw_count.tsv)
# The v11 release ships no marker set, so there is no copies_per_genome
# matrix; the v9 one in data/<cohort>/archive/ is a different run and is not
# mixed in.
profile_unit_path <- function(cohort, unit) {
    file <- switch(unit,
        rpm  = "profile_unit_rpm.tsv",
        raw  = "profile_unit_raw_count.tsv",
        copies_per_genome = stop(paste0(
            "copies_per_genome is not in the refdb v11 profile run (no marker ",
            "set); use rpm or raw")),
        stop(sprintf("Unknown profile unit '%s' — use rpm or raw", unit))
    )
    path <- sprintf("data/%s/%s", cohort, file)
    if (!file.exists(path)) {
        stop(sprintf("No %s profile matrix for %s at %s", unit, cohort, path))
    }
    path
}

# Wide matrix, one row per reported unit, first column `gene`, columns named as
# in the run (fastq basenames for HELIUS). Errors if the matrix and the release
# disagree on which units carry a count.
read_profile_matrix <- function(cohort = c("HELIUS", "SALT", "BEAM"),
                                unit = c("rpm", "raw")) {
    cohort <- match.arg(cohort)
    unit   <- match.arg(unit)
    m <- read_tsv(profile_unit_path(cohort, unit), show_col_types = FALSE) %>%
        rename(gene = unit)
    reported <- profile_reported_units()
    has_count <- m$gene[rowSums(!is.na(select(m, -gene))) > 0]
    if (!setequal(has_count, reported)) {
        stop(sprintf(paste0("%s %s matrix and refdb %s report levels disagree. ",
                            "Count but not reported: %s. Reported but no count: %s"),
                     cohort, unit, profile_refdb_version,
                     paste(setdiff(has_count, reported), collapse = ", "),
                     paste(setdiff(reported, has_count), collapse = ", ")))
    }
    out <- m %>% filter(gene %in% reported)
    n_na <- sum(is.na(select(out, -gene)))
    if (n_na > 0) {
        stop(sprintf("%s %s matrix: %d NA cells in reported units", cohort, unit, n_na))
    }
    out
}

# Long gene x sample counts with cohort sample IDs. Errors out if the
# crosswalk fails to resolve the matrix columns.
read_profile_counts <- function(cohort = c("HELIUS", "SALT", "BEAM"),
                                long = TRUE,
                                unit = c("rpm", "raw")) {
    cohort <- match.arg(cohort)
    unit   <- match.arg(unit)
    out <- read_profile_matrix(cohort, unit) %>%
        pivot_longer(-gene, names_to = "sampleID", values_to = "value")

    if (cohort == "HELIUS" && any(str_detect(out$sampleID, "^HELIUS\\.Metagenome\\."))) {
        xw <- profile_sample_crosswalk()
        unresolved <- setdiff(unique(out$sampleID), xw$fastq)
        if (length(unresolved) > 0) {
            stop(sprintf(paste0("%d profile column(s) not in any HELIUS samplesheet, ",
                                "so they cannot be mapped to a cohort sampleID: %s"),
                         length(unresolved),
                         paste(head(unresolved, 5), collapse = ", ")))
        }
        out <- out %>%
            rename(fastq = sampleID) %>%
            inner_join(xw, by = "fastq") %>%
            select(gene, sampleID, value)
    }

    out <- out %>% rename(!!unit := value)
    if (long) out else out %>% pivot_wider(names_from = gene, values_from = !!unit)
}

# sample_id x gene wide table for the trial cohorts (SALT, BEAM), the shape the
# trial profiling scripts work in.
read_trial_profile <- function(cohort = c("SALT", "BEAM"), unit = c("rpm", "raw")) {
    cohort <- match.arg(cohort)
    unit   <- match.arg(unit)
    read_profile_matrix(cohort, unit) %>%
        pivot_longer(-gene, names_to = "sample_id", values_to = "value") %>%
        pivot_wider(names_from = gene, values_from = value)
}
