# Shared detector-quality classification for the PROFILING layer
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The read-scale counterpart to scripts/detector_classes.R. Every profiling
# script sources this file instead of redefining the rule, for the same reason:
# a gate that drifted between scripts would change results silently.
#
# SCALE. This file benchmarks osmotool PROFILE: DIAMOND blastx of simulated
# 150 bp reads against the reference database, then a DIAMOND+HMM cascade.
# Nothing here transfers to the annotation layer, which scores whole Prodigal
# proteins at the GA cutoff — use scripts/detector_classes.R there.
#
# UNIT. profile mode has no gene lengths, so the matrix is RPM, not RPKM
# (osmotool quantifier.compute_rpm: raw_count * 1e6 / total_reads). Script
# headers that call it "RPKM-like" are describing the formula shape.
#
# REFDB VERSION. All three cohorts' profile_gene_counts.tsv are refdb v9:
# teaA is present and otsA, murB, mrpC, trkH, ktrB and ktrD are absent, which
# is exactly v9's profile_excluded_families list. murB leaving the panel means
# the profiling layer has no second housekeeping gene; galE is the only one
# left, and see scripts/1_helius/3_osmorich/gene_panel.R on whether galE
# qualifies as one.
#
# TWO ERROR CHANNELS, AND THE CASCADE ONLY CLOSES ONE
# v9's summary.tsv splits a family's false-positive reads into
#
#   fp        reads from the family's OWN hard negatives — proteins carrying
#             its Pfam domain but not the gene (betL vs betT/caiT)
#   fp_cross  reads that truly belong to ANOTHER family in the panel
#
# so precision = tp/(tp+fp) and precision_panel = tp/(tp+fp+fp_cross).
#
# production profile runs a cascade: a DIAMOND call on a flagged family is
# kept only if the read also clears a short-read-calibrated HMM bit score for
# that same family. Per 11_compute_metrics.build_profile_cascade_config, the
# check asks only whether the read scores against the HMM of the family
# DIAMOND called, so it rejects reads that are not that gene at all and it
# does NOT reject a close paralog's read, which carries the same domain and
# clears the threshold. The cascade closes the fp channel and leaves fp_cross
# open. Every family whose precision fell below the cascade threshold is
# flagged, so the fp channel is addressed panel-wide; fp_cross is not
# addressed anywhere.
#
# The cascade's effect on this cohort is large and measurable: betA's HELIUS
# median went 73.7 -> 0.054 RPM from v8 to v9 (Spearman 0.20 across the 950
# shared cells), gshA 2.93 -> 0.073, opuAC to all zeros. Those are the
# families the fp channel flagged. The release does not measure post-cascade
# precision, so cascade_burden below reports how much the HMM check has to
# remove, and the realised level after it is unverified.
#
# SO THE GATE IS ON ATTRIBUTION, NOT ON PRECISION
# The old rule dropped families with per-read DIAMOND precision < 0.7. It
# dropped betA, betB, ectB, mscS, proP and proX — all fp-channel problems the
# cascade now closes — and it kept ktrA, opuBA, opuBB, opuCA and opuCB, where
# 9-42% of the reads belong to a different family in the same paralog group
# and no stage of the pipeline can separate them. Precision says how clean a
# number is; cross_share says whether the number belongs to the family at
# all. Only the second is a reason to refuse the family a row in a per-gene
# association test, so that is what the gate uses.
#
# CROSS_SHARE CUT. max_cross_share = 0.05: more than one read in twenty
# attributed to the family belongs to a different panel family. The panel
# falls either side of it with some room — ktrB 0.071, ktrA 0.130, opuBA
# 0.225, opuCB 0.263, opuBB 0.422 above; mrpB 0.048, opuBC 0.036, opuAB
# 0.035, proX 0.034 below — so mrpB is the one near-miss and the 0.03-0.05
# band is the only place the cut does work. Override with
# SALTBEAM_MAX_CROSS_SHARE for a sensitivity run.
#
# fp_cross is a share of the benchmark's own read mix, so it inherits that
# mix's sampling: a family benchmarked alongside a large paralog read set
# looks worse than one benchmarked alongside a small one. It is the right
# quantity for ranking families within this panel and it is not a rate that
# transfers to another panel.
#
# RECALL VARIES THREEFOLD, SO NEVER COMPARE RPM BETWEEN FAMILIES
# Per-read recall runs from 0.26 (opuBC) to 0.96 (kdpA), and it is the clean
# detectors that are least sensitive — mrpB 0.43, mrpG 0.50, mrpE 0.57, cspA
# 0.65, ectA 0.67, ectC 0.67. A family's RPM is its true abundance scaled by
# its own recall, so "mrpG is half as abundant as kdpA" is a statement about
# the detectors. Within one family across samples the scaling cancels, which
# is the comparison the profiling scripts actually make.
#
# Section 1: v9 read-scale detector classification
# Section 2: Helpers for callers
# Section 3: Loading the count matrices

library(tidyverse)

# Bin-prevalence filter applied by profile_gene_gate() below, on top of the
# attribution gate. Two independent cuts: the gate asks whether a read belongs
# to the family, the omnipresence list asks whether the family discriminates.
source("scripts/omnipresent_genes.R")

# Cohort switch for the HELIUS layer (SALTBEAM_HELIUS_COHORT). Sourced here so
# every profiling script has apply_cohort() and cohort_out() available; it
# filters nothing until a script calls them.
source("scripts/helius_cohort.R")

profile_summary_path  <- "data/refdb_v9_read_summary.tsv"
profile_cascade_path  <- "data/refdb_v9_profile_cascade.tsv"
profile_excluded_path <- "data/refdb_v9_profile_excluded_families.txt"

# Reads SALTBEAM_MAX_CROSS_SHARE, defaults to 0.05.
max_cross_share <- function() {
    v <- suppressWarnings(as.numeric(Sys.getenv("SALTBEAM_MAX_CROSS_SHARE", "0.05")))
    if (is.na(v) || v < 0 || v > 1) {
        stop("SALTBEAM_MAX_CROSS_SHARE must be a number in [0, 1]")
    }
    v
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 1: v9 read-scale detector classification
# ══════════════════════════════════════════════════════════════════════════════

# One row per benchmarked family, DIAMOND rows only — the HMM rows describe
# hmmsearch run alone, which is not what profile does.
profile_detector_table <- function(summary_path = profile_summary_path,
                                   cascade_path = profile_cascade_path,
                                   cut = max_cross_share()) {
    casc <- read_tsv(cascade_path, show_col_types = FALSE) %>%
        select(family, needs_cascade_check, hmm_short_read_threshold)

    read_tsv(summary_path, show_col_types = FALSE) %>%
        filter(method == "diamond") %>%
        left_join(casc, by = "family") %>%
        mutate(
            # Share of this family's calls that belong to another panel family.
            # The cascade cannot remove these.
            cross_share = fp_cross / (tp + fp + fp_cross),

            cascaded = !is.na(needs_cascade_check) & needs_cascade_check == "yes",

            # Fraction of DIAMOND's own-negative calls the HMM check has to
            # remove. 0 for a family that never needed the cascade.
            cascade_burden = if_else(cascaded, 1 - precision, 0),

            # Expected RPM in a sample containing none of the family, from
            # calls on the shared random bacterial background. Depth cancels:
            # both this and the matrix are per million reads. DIAMOND-only, so
            # it overstates the floor for every cascaded family.
            floor_rpm_precascade = background_fp_per_million,

            # paralog_mixed      -> the number mixes families in paralog_group
            # cascade_dependent  -> attributable, level rests on the HMM check
            # clean              -> attributable, no own-negative problem
            detector_class = case_when(
                cross_share >= cut ~ "paralog_mixed",
                cascaded           ~ "cascade_dependent",
                TRUE               ~ "clean"
            ),

            abundance_reading = case_when(
                detector_class == "paralog_mixed" ~
                    "group-level only (co-varies with paralog_group)",
                detector_class == "cascade_dependent" ~
                    "within-family across samples; absolute level unverified",
                TRUE ~ "within-family across samples"
            )
        ) %>%
        select(family, tp, fp, fp_cross, precision, precision_panel, recall,
               cross_share, cascaded, hmm_short_read_threshold, cascade_burden,
               floor_rpm_precascade, hard_negative_fp_per_million,
               paralog_group, detector_class, abundance_reading)
}

# ══════════════════════════════════════════════════════════════════════════════
# Section 2: Helpers for callers
# ══════════════════════════════════════════════════════════════════════════════

# Attach the classification to any gene-level table, dropping nothing. Families
# with no v9 benchmark row (the two fused entries) come back class
# "uncalibrated" with a warning.
annotate_profile_class <- function(df, gene_col = "gene",
                                   summary_path = profile_summary_path,
                                   cascade_path = profile_cascade_path) {
    d <- profile_detector_table(summary_path, cascade_path) %>%
        select(family, detector_class, abundance_reading, precision,
               precision_panel, recall, cross_share, cascade_burden,
               paralog_group, floor_rpm_precascade)
    out <- df %>%
        left_join(d, by = setNames("family", gene_col)) %>%
        mutate(detector_class = replace_na(detector_class, "uncalibrated"),
               abundance_reading = replace_na(abundance_reading,
                                              "not benchmarked at read scale"))
    missing <- setdiff(unique(df[[gene_col]]), d$family)
    if (length(missing) > 0) {
        warning(sprintf("No v9 read-scale benchmark row, class uncalibrated: %s",
                        paste(sort(missing), collapse = ", ")))
    }
    out
}

# Families that cannot carry the stated use.
#   "attribution" — a per-gene association test, where a hit has to belong to
#                   that gene: drops paralog_mixed and anything unbenchmarked
#   "level"       — a statement about absolute abundance or a comparison
#                   between families: drops everything except clean
genes_unusable_for_profile <- function(use, genes = NULL,
                                       summary_path = profile_summary_path,
                                       cascade_path = profile_cascade_path) {
    stopifnot(use %in% c("attribution", "level"))
    d <- profile_detector_table(summary_path, cascade_path)
    bad <- if (use == "attribution") {
        d$family[d$detector_class == "paralog_mixed"]
    } else {
        d$family[d$detector_class != "clean"]
    }
    if (is.null(genes)) return(sort(bad))
    sort(union(intersect(genes, bad), setdiff(genes, d$family)))
}

# The gate the profiling scripts call. Returns `genes` minus the families that
# cannot support a per-gene association, and says on stdout what went and why.
#
# Two cuts, reported separately because they answer different questions. The
# attribution gate drops families whose reads belong to a paralog; the
# omnipresence list (scripts/omnipresent_genes.R) drops families carried by
# most bins, which discriminate nothing. Set drop_omnipresent = FALSE to get
# the pre-filter panel for a sensitivity run.
#
# include_paralog_mixed = TRUE keeps paralog_mixed families in (skips that
# part of the attribution drop). Their RPM is still real panel-level
# abundance — it just can't be attributed to one specific family within its
# paralog group — so a summed statistic like gene_load can use it even though
# a per-gene association test (the default use) cannot.
profile_gene_gate <- function(genes, use = "attribution",
                              summary_path = profile_summary_path,
                              cascade_path = profile_cascade_path,
                              drop_omnipresent = TRUE,
                              include_paralog_mixed = FALSE) {
    drop <- genes_unusable_for_profile(use, genes, summary_path, cascade_path)
    if (include_paralog_mixed) {
        d_cls <- profile_detector_table(summary_path, cascade_path)
        paralog_mixed <- d_cls$family[d_cls$detector_class == "paralog_mixed"]
        drop <- setdiff(drop, paralog_mixed)
    }
    keep <- setdiff(genes, drop)
    omni <- if (drop_omnipresent) intersect(keep, omnipresent_genes) else character(0)
    keep <- setdiff(keep, omni)
    d <- profile_detector_table(summary_path, cascade_path) %>%
        filter(family %in% genes)
    cls <- table(factor(c(d$detector_class,
                          rep("uncalibrated", length(setdiff(genes, d$family))))))
    cat(sprintf("Profile detector classes (read scale, refdb v9, %d genes): %s\n",
                length(genes),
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
    cat(sprintf("Profile detector classes (read scale, refdb v9, %d families): %s\n",
                nrow(d),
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

# HELIUS's v9 profile run named its columns after the fastq basenames
# (HELIUS.Metagenome.100018.Fecal.BA.NA) where the cohort tables and the v8
# matrix use the samplesheet sample column (HELIBA_100018). The overlap with
# clinicaldata_long.RDS is zero, so an inner_join on the raw matrix returns no
# rows and every downstream model silently fits on nothing. The samplesheets
# hold the authoritative crosswalk, since they pair both names on one line.
#
# SALT and BEAM were run with the samplesheet names already, so their matrices
# need no crosswalk; `cohort` picks which applies.
profile_sample_crosswalk <- function() {
    map_dfr(1:3, ~read_csv(sprintf("data/HELIUS/samplesheet_%d.csv", .x),
                           show_col_types = FALSE)) %>%
        transmute(sampleID = sample,
                  fastq = str_remove(basename(short_reads_1), "\\.1\\.fq\\.gz$")) %>%
        distinct()
}

# Three profiling-layer quantifications of the same DIAMOND+HMM calls, all
# gene x sample, all refdb v9, for HELIUS, SALT and BEAM:
#   rpm               raw_count * 1e6 / total_reads (profile_rpm.tsv, same
#                      file as the long-standing profile_gene_counts.tsv —
#                      kept for scripts that still name the latter)
#   raw               raw read count assigned to the family (profile_raw_count.tsv)
#   copies_per_genome raw count scaled by sample sequencing depth and the
#                      community's average genome size, i.e. an estimate of
#                      gene copies per bacterial cell rather than per read
#                      (profile_copies_per_genome.tsv) — see
#                      scripts/genome_size_controls.R for why RPM alone
#                      conflates abundance with community genome size.
# Never mix units in one column: a cross-family RPM comparison is already
# invalid (see RECALL VARIES THREEFOLD above), and copies_per_genome and raw
# add a second, independent scale underneath that.
profile_unit_path <- function(cohort, unit) {
    file <- switch(unit,
        rpm               = "profile_rpm.tsv",
        raw               = "profile_raw_count.tsv",
        copies_per_genome = "profile_copies_per_genome.tsv",
        stop(sprintf("Unknown profile unit '%s' — use rpm, raw or copies_per_genome", unit))
    )
    path <- sprintf("data/%s/%s", cohort, file)
    if (!file.exists(path) && unit == "rpm") {
        # Pre-unit-split cohorts only ever had profile_gene_counts.tsv (RPM).
        path <- sprintf("data/%s/profile_gene_counts.tsv", cohort)
    }
    if (!file.exists(path)) {
        stop(sprintf("No %s profile matrix for %s at %s", unit, cohort, path))
    }
    path
}

# Long gene x sample counts with cohort sample IDs. Errors out if the
# crosswalk fails to resolve the matrix columns.
read_profile_counts <- function(cohort = c("HELIUS", "SALT", "BEAM"),
                                long = TRUE,
                                unit = c("rpm", "raw", "copies_per_genome")) {
    cohort <- match.arg(cohort)
    unit   <- match.arg(unit)
    m <- read_tsv(profile_unit_path(cohort, unit), show_col_types = FALSE)
    out <- m %>% pivot_longer(-gene, names_to = "sampleID", values_to = "value")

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
