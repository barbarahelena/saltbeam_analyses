# Outcome panels and the FDR family they define
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The 13 outcomes are four constructs, not one. Every heatmap script sources
# this file so the grouping and the correction cannot drift between them, the
# same reason scripts/detector_classes.R and scripts/profile_detectors.R are
# shared.
#
# THE PANELS
#   BP         SBP, DBP, MAP, HT_BPMed
#   Glucose    HbA1c, DM
#   Lipids     TC, HDL, LDL, Trig
#   Adiposity  BMI, WHR, MetSyn
#
# MetSyn sits with adiposity. Its criteria span all four panels, so wherever it
# goes it is partly a restatement of its neighbours; central obesity is the
# component that drives it in this cohort, and putting it here keeps it out of
# the BP and lipid panels where that redundancy would be hardest to see.
#
# WHY THE FDR FAMILY IS THE PANEL
# The old convention corrected once per outcome across genes: 26 tests, applied
# 13 times. That treats SBP, DBP and MAP as three independent questions when
# their change scores correlate above 0.9, and it treats TC and LDL as two when
# they correlate 0.965. Correcting across a panel asks the question the panel
# actually poses — does osmoadaptation gene abundance track blood pressure, or
# glycaemia, or lipids, or adiposity — and charges the full cost of scanning
# every gene and every version of that outcome to find out.
#
# It is a stricter correction, by a factor of the panel's width: a lipid hit
# now competes with 4 outcomes x however many genes, where before it competed
# with genes alone.
#
# WHAT panel_fdr() POOLS, AND WHAT IT KEEPS SEPARATE
# `within` names the columns that identify an independently fitted sample.
# Pass timepoint and ethnicity there: baseline and follow-up are the same
# people measured a median 6.3 years apart and the ethnic strata are different people,
# so a test in one is not a repeat of the same test in another, and pooling
# them would hide the fact that the adjusted hits do not replicate between
# visits, which is the most informative thing in these results.
#
# Do NOT pass `model` to `within`. Adjusted and unadjusted are two views of one
# test, so they are corrected separately by passing model there — which is what
# every caller does, since the two are plotted as separate figures.
#
# STARS COME FROM q, NOT p
# A corrected heatmap has to show the correction. `*` `**` `***` are q < 0.05,
# 0.01, 0.001 within the panel; a middle dot marks a cell that reached nominal
# p < 0.05 and did not survive. Under the old convention the stars were raw p
# and the q column sat unread in the CSV.

library(tidyverse)

outcome_panel_levels <- c("BP", "Glucose", "Lipids", "Adiposity")

# One row per outcome: display label, panel, and whether the model is a glm.
outcome_panel_table <- function() {
    tribble(
        ~outcome,   ~label,                ~panel,       ~binary,
        "SBP",      "SBP",                 "BP",         FALSE,
        "DBP",      "DBP",                 "BP",         FALSE,
        "MAP",      "MAP",                 "BP",         FALSE,
        "HT_BPMed", "Hypertension",        "BP",         TRUE,
        "HbA1c",    "HbA1c",               "Glucose",    FALSE,
        "DM",       "Diabetes",            "Glucose",    TRUE,
        "TC",       "Total chol.",         "Lipids",     FALSE,
        "HDL",      "HDL",                 "Lipids",     FALSE,
        "LDL",      "LDL",                 "Lipids",     FALSE,
        "Trig",     "Triglycerides",       "Lipids",     FALSE,
        "BMI",      "BMI",                 "Adiposity",  FALSE,
        "WHR",      "WHR",                 "Adiposity",  FALSE,
        "MetSyn",   "Metabolic syndrome",  "Adiposity",  TRUE
    ) %>%
        mutate(panel = factor(panel, levels = outcome_panel_levels))
}

# Human-readable panel heading, for figure titles.
outcome_panel_label <- function(panel) {
    c(BP        = "blood pressure",
      Glucose   = "glycaemia",
      Lipids    = "lipids",
      Adiposity = "adiposity")[as.character(panel)]
}

# Lowercase slug for filenames.
outcome_panel_slug <- function(panel) tolower(as.character(panel))

# The outcomes in one panel, in display order.
panel_outcomes <- function(panel) {
    outcome_panel_table() %>% filter(panel == !!panel) %>% pull(outcome)
}

# Named label vector for one panel, for scale_x_discrete(labels = ...).
panel_outcome_labels <- function(panel) {
    d <- outcome_panel_table() %>% filter(panel == !!panel)
    setNames(d$label, d$outcome)
}

# All 13 labels, for a script that still wants one combined view.
all_outcome_labels <- function() {
    d <- outcome_panel_table()
    setNames(d$label, d$outcome)
}

# Attach panel and label to any results table, and make outcome a factor in
# display order. Warns about outcomes with no panel (CVD is deliberately
# excluded upstream) and drops them.
add_outcome_panel <- function(df, outcome_col = "outcome") {
    tab <- outcome_panel_table()
    unknown <- setdiff(unique(df[[outcome_col]]), tab$outcome)
    if (length(unknown) > 0) {
        warning(sprintf("No panel for these outcomes, dropped: %s",
                        paste(sort(unknown), collapse = ", ")))
    }
    # Drop any panel/label already present: a results CSV written by an
    # upstream script carries both, and joining onto them would silently give
    # panel.x / panel.y and break every group_by(panel) downstream.
    df %>%
        select(-any_of(c("panel", "label"))) %>%
        inner_join(tab %>% select(outcome, label, panel),
                   by = setNames("outcome", outcome_col)) %>%
        mutate(!!outcome_col := factor(.data[[outcome_col]], levels = tab$outcome))
}

# Benjamini-Hochberg within each panel, crossed with `within`. Adds qval and
# the star label. Overwrites any qval already present, so a results file
# carries exactly one q per test.
#
#   within  columns identifying an independently fitted sample, plus `model`
#           where a script fits both an adjusted and an unadjusted version
panel_fdr <- function(df, within = NULL, p_col = "pval") {
    if (!"panel" %in% names(df)) {
        stop("panel_fdr() needs a `panel` column — call add_outcome_panel() first")
    }
    within <- intersect(within, names(df))
    df %>%
        group_by(across(all_of(c("panel", within)))) %>%
        mutate(qval = p.adjust(.data[[p_col]], method = "fdr")) %>%
        ungroup() %>%
        mutate(sig = case_when(
            qval < 0.001            ~ "***",
            qval < 0.01             ~ "**",
            qval < 0.05             ~ "*",
            .data[[p_col]] < 0.05   ~ "•",
            TRUE                    ~ ""))
}

# The significance markers for a heatmap, as two geom_text layers.
#
# Two layers and not one because the glyphs do not share a baseline:
# asterisks sit at the top of their em box and need nudging down to look
# centred in a cell, while a bullet is already on the middle line and the same
# nudge drops it below centre. One vjust cannot serve both.
#
# Asterisks are drawn bold: at the sizes these grids allow, a hairline
# asterisk on a saturated tile is the first thing to disappear.
panel_sig_layers <- function(size = 4.6) {
    list(
        geom_text(aes(label = if_else(sig == "•", "", sig)),
                  size = size, vjust = 0.78, fontface = "bold", na.rm = TRUE),
        geom_text(aes(label = if_else(sig == "•", "•", "")),
                  size = size * 0.85, vjust = 0.5, na.rm = TRUE)
    )
}

# Legend line for a figure whose stars came from panel_fdr().
panel_fdr_legend <- function(panel, n_tests = NULL) {
    base <- sprintf("FDR within the %s panel: * q<0.05   ** q<0.01   *** q<0.001   • nominal p<0.05 only",
                    outcome_panel_label(panel))
    if (is.null(n_tests)) base else sprintf("%s   (%d tests)", base, as.integer(round(n_tests)))
}

# Per-panel test counts and survivor counts, for script logs.
report_panel_fdr <- function(df, within = NULL) {
    within <- intersect(within, names(df))
    df %>%
        group_by(across(all_of(c("panel", within)))) %>%
        summarise(n_tests = n(),
                  nominal = sum(pval < 0.05, na.rm = TRUE),
                  q05     = sum(qval < 0.05, na.rm = TRUE),
                  .groups = "drop") %>%
        arrange(panel) %>%
        as.data.frame() %>%
        print(row.names = FALSE)
}
