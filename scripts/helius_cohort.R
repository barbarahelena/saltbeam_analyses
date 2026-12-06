# Cohort switch for the HELIUS BP layer — full cohort, or a restricted one
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# scripts/1_helius/4_hba1c/ shows that glycaemia is the loudest channel in this
# cohort's osmoadaptation signal. That makes every BP result ambiguous: a gene
# that tracks SBP may be tracking the metabolic state that raises SBP, or the
# drugs that state is treated with. This file defines cohorts that close those
# channels, so a BP analysis can be read with the suspect group removed.
#
# It is sourced by scripts/profile_detectors.R and by
# scripts/1_helius/3_osmorich/gene_panel.R, which every script in those two
# layers already sources, so the functions are available without a new source
# line. A few scripts set out_dir before they load either of those, and those
# source this file directly.
#
# HOW A SCRIPT OPTS IN
# By loading its clinical table through helius_clinical() in place of
# readRDS("data/HELIUS/clinicaldata_long.RDS"). That call is the marker: a
# script reading the RDS directly is outside this switch and always runs on
# the full cohort, which is what the glycaemia (4_hba1c), diet and lipid
# scripts do. Nothing is filtered implicitly.
#
# THE COHORTS (SALTBEAM_HELIUS_COHORT, default "all")
#
#   all       Every participant. Nothing changes unless the variable is set, so
#             the full-cohort results stay reproducible from the same scripts.
#
#   nodm      DM == "Yes" at either visit. Drops 531 of 3493: 316 diabetic at
#             both visits, 33 baseline only, 182 follow-up only.
#
#   nodrugs   Metformin == "Yes" or LLD == "Yes" at either visit. Drops 876 of
#             3493 (371 on metformin, 786 on a lipid-lowering drug, 281 on
#             both). This is the wider question: not who has the disease, but
#             who is being treated for it. 137 diabetics who take neither drug
#             stay in, so DM is NOT degenerate here.
#
# WHY LLD AND NOT Statins
# The clinical table has both, and Statins is the more specific variable, but
# it is recorded at baseline only — every follow-up value is missing. LLD is
# recorded at both visits, and at baseline the two almost coincide: 402 of the
# 422 LLD users are on a statin. So LLD is what the either-visit rule can
# actually be applied to, at the cost of also excluding the ~20 people on a
# non-statin lipid-lowering drug.
#
# THE RULE IS ALWAYS "AT EITHER VISIT"
# A participant meeting the condition at baseline OR at follow-up is dropped
# from both visits. Two reasons for the wider rule over dropping each visit's
# own cases. It holds the cohort constant across visits, so a baseline and a
# follow-up coefficient are from the same people and the change-score analyses
# use the same participants as the cross-sectional ones. And it removes the
# people who are on the trajectory at baseline without yet carrying the label —
# 182 of them for DM.
#
# MISSING VALUES ARE NOT AN EXCLUSION. A participant is dropped only on an
# explicit "Yes". apply_cohort() prints how many kept rows have the defining
# variable missing, so a cohort built on a sparse variable shows it.
#
# COVARIATES THAT GO CONSTANT
# Each cohort names the covariates it flattens: Metformin in nodm (in HELIUS,
# Metformin == "Yes" occurs only where DM == "Yes"), and both Metformin and
# LLD in nodrugs by construction. A model specification carrying one of those
# terms cannot be fitted, so cohort_drop_drug_specs() removes it. Nothing is
# lost: with no users left there is no confounding by that drug to adjust for.
#
# THE BP PANEL ONLY
# In any restricted cohort the outcome set is intersected with the BP panel
# from scripts/outcome_panels.R (SBP, DBP, MAP, HT_BPMed). In nodm that is
# forced — DM has no cases and HbA1c among people selected for not being
# diabetic is a restricted-range variable. In nodrugs it is a scope choice:
# untreated lipids would be a perfectly interpretable outcome, arguably a
# cleaner one than treated lipids, but the question being asked here is about
# BP. The effect that matters either way: the FDR family is the BP panel in
# every cohort, so a q value is comparable cell-for-cell across all three.
#
# WHERE RESULTS GO
# Each analysis writes to a subdirectory of its own results directory named
# after the cohort, so the cohorts sit beside each other and the full-cohort
# output is never overwritten.
#
# SCOPE: HELIUS only. SALT-3 carries a self-reported diabetes history for 23
# of 82 participants, a quarter of a small trial and a different construct from
# HELIUS's DM; BEAM has no diabetes, HbA1c or lipid-drug variable at all.
# Neither trial is filtered here.

library(tidyverse)

source("scripts/outcome_panels.R")

helius_clinical_path <- "data/HELIUS/clinicaldata_long.RDS"

# One entry per cohort. `exclude` returns TRUE for rows whose participant is
# dropped; `constant_covars` names the covariates the exclusion flattens.
cohort_specs <- list(
    all = list(
        label           = "all participants",
        defining_vars   = character(0),
        exclude         = NULL,
        constant_covars = character(0)
    ),
    nodm = list(
        label           = "diabetics excluded",
        defining_vars   = "DM",
        exclude         = function(d) !is.na(d$DM) & d$DM == "Yes",
        constant_covars = "Metformin"
    ),
    nodrugs = list(
        label           = "metformin and lipid-lowering drug users excluded",
        defining_vars   = c("Metformin", "LLD"),
        exclude         = function(d) (!is.na(d$Metformin) & d$Metformin == "Yes") |
                                      (!is.na(d$LLD)       & d$LLD       == "Yes"),
        constant_covars = c("Metformin", "LLD")
    )
)

# The active cohort; override with SALTBEAM_HELIUS_COHORT.
helius_cohort <- function() {
    m <- tolower(trimws(Sys.getenv("SALTBEAM_HELIUS_COHORT", "all")))
    if (!nzchar(m)) m <- "all"
    if (!m %in% names(cohort_specs)) {
        stop(sprintf("SALTBEAM_HELIUS_COHORT must be one of %s, got '%s'",
                     paste(sQuote(names(cohort_specs)), collapse = ", "), m))
    }
    m
}

cohort_spec <- function(cohort = helius_cohort()) cohort_specs[[cohort]]

# Short description for logs and figure subtitles.
cohort_tag <- function(cohort = helius_cohort()) cohort_spec(cohort)$label

# Session-level state: excluded-ID lists per cohort, and the banner flag.
.cohort_state <- new.env(parent = emptyenv())

# Participant IDs the active cohort excludes, on the at-either-visit rule.
cohort_excluded_ids <- function(cohort = helius_cohort(),
                                clin_path = helius_clinical_path) {
    spec <- cohort_spec(cohort)
    if (is.null(spec$exclude)) return(character(0))
    key <- paste0("drop_", cohort)
    if (is.null(.cohort_state[[key]])) {
        clin <- readRDS(clin_path)
        .cohort_state[[key]] <- unique(as.character(clin$ID[spec$exclude(clin)]))
    }
    .cohort_state[[key]]
}

# Covariates the active cohort flattens to a single level.
cohort_constant_covars <- function(cohort = helius_cohort()) {
    cohort_spec(cohort)$constant_covars
}

# Drop the excluded participants from a clinical table and report what went.
# Keyed on ID, so it applies whether the table is one visit, both visits long,
# or one row per participant wide.
apply_cohort <- function(clin, id_col = "ID", cohort = helius_cohort(),
                         quiet = FALSE) {
    if (cohort == "all") return(clin)
    if (!id_col %in% names(clin)) {
        stop(sprintf("apply_cohort() needs an '%s' column to key on", id_col))
    }

    drop_ids <- cohort_excluded_ids(cohort)
    keep     <- !as.character(clin[[id_col]]) %in% drop_ids
    out      <- clin[keep, , drop = FALSE]

    if (!quiet) {
        vars    <- intersect(cohort_spec(cohort)$defining_vars, names(out))
        n_miss  <- if (length(vars) == 0) NA_integer_
                   else sum(Reduce(`|`, lapply(vars, function(v) is.na(out[[v]]))))
        message(sprintf(
            "cohort=%s: %d of %d rows kept (%d participants dropped on the at-either-visit rule)%s",
            cohort, nrow(out), nrow(clin),
            length(unique(as.character(clin[[id_col]][!keep]))),
            if (is.na(n_miss)) "" else
                sprintf("; %d kept rows are missing %s", n_miss, paste(vars, collapse = "/"))))
    }
    out
}

# The cohort-aware loader. Every HELIUS BP script loads through this instead of
# reading the RDS, which is how it opts in to SALTBEAM_HELIUS_COHORT.
helius_clinical <- function(path = helius_clinical_path, id_col = "ID") {
    if (is.null(.cohort_state$announced)) {
        report_cohort()
        .cohort_state$announced <- TRUE
    }
    apply_cohort(readRDS(path), id_col = id_col)
}

# Results directory for the active cohort.
cohort_out <- function(path, cohort = helius_cohort()) {
    if (cohort == "all") path else file.path(path, cohort)
}

# Restrict an outcome set to the BP panel in any restricted cohort. Takes a
# character vector of outcome names or a named list/vector of outcome -> axis
# label, and returns the same shape.
cohort_keep_outcomes <- function(outcomes, cohort = helius_cohort()) {
    if (cohort == "all") return(outcomes)
    bp <- panel_outcomes("BP")
    if (is.null(names(outcomes))) outcomes[outcomes %in% bp]
    else                          outcomes[names(outcomes) %in% bp]
}

# Drop model specifications carrying a covariate this cohort flattens. Takes a
# named list of specifications, returns the ones that survive.
cohort_drop_drug_specs <- function(specs, cohort = helius_cohort()) {
    flat <- cohort_constant_covars(cohort)
    if (length(flat) == 0) return(specs)
    hits <- vapply(specs, function(s) {
        terms <- as.character(unlist(s))
        any(vapply(flat, function(v) any(grepl(v, terms, fixed = TRUE)), logical(1)))
    }, logical(1))
    if (any(hits)) {
        message(sprintf("cohort=%s: dropped %d specification(s) carrying %s: %s",
                        cohort, sum(hits), paste(flat, collapse = "/"),
                        paste(names(specs)[hits], collapse = ", ")))
    }
    specs[!hits]
}

# One-line banner for a script log, so a results directory can be traced back
# to the cohort it was fitted in.
report_cohort <- function(cohort = helius_cohort()) {
    message(sprintf("\n== Cohort: %s (SALTBEAM_HELIUS_COHORT=%s) ==",
                    cohort_tag(cohort), cohort))
    if (cohort != "all") {
        message(sprintf("   %d participants excluded; outcomes restricted to the BP panel: %s",
                        length(cohort_excluded_ids(cohort)),
                        paste(panel_outcomes("BP"), collapse = ", ")))
    }
    invisible(cohort)
}
