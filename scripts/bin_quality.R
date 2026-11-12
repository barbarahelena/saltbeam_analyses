# Shared bin-quality tier for every script that filters assemblies
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Sourced rather than redefined per script, for the same reason as
# scripts/detector_classes.R and scripts/1_helius/3_osmorich/gene_panel.R: a
# quality bar that drifted between scripts would change results silently, and
# this one already did — see 1_bin_quality_taxonomy_helius.R on the flag that
# was named mimag_hq while holding the MEDIUM thresholds.
#
# THE TIERS, from 1_bin_quality_taxonomy_helius.R:
#   hq      completeness > 90, contamination < 5   (5496 bins, 720 species)
#   medium  completeness >= 50, contamination < 10 (12965 bins, 1214 species)
#
# HQ is the default. Switch tier for a sensitivity run without editing any
# script:
#   SALTBEAM_BIN_TIER=medium pixi run helius-annotation
#
# WHICH TIER ANSWERS WHICH QUESTION
# HQ for anything comparing families to each other — prevalence, the
# transport-versus-synthesis contrast, carriage. Incompleteness removes genes a
# bin really carries, and it does so unevenly across families, so the medium
# set compresses precisely the contrast those analyses rest on.
#
# Medium for taxonomic breadth — how many distinct taxa carry a family. HQ
# drops 494 species, and not at random: they skew to lower-abundance uncultured
# lineages, so an HQ breadth count understates breadth by construction.
#
# Either tier for the absence claims. They are near-invariant, which is the
# point of reporting both: ectoine's 95% upper bound is 0.276% of species under
# medium and 0.430% under HQ, and both come to fewer than about three species,
# because a smaller survey and a higher per-genome sensitivity cancel.

bin_quality_tiers <- c("hq", "medium")

# The tier this run uses. Reads SALTBEAM_BIN_TIER, defaults to "hq".
bin_quality_tier <- function() {
    tier <- tolower(trimws(Sys.getenv("SALTBEAM_BIN_TIER", "hq")))
    if (!nzchar(tier)) tier <- "hq"
    if (!tier %in% bin_quality_tiers) {
        stop(sprintf("SALTBEAM_BIN_TIER must be one of %s, got '%s'",
                     paste(bin_quality_tiers, collapse = " / "), tier))
    }
    tier
}

# The bin_annotation_merged.csv column for the active tier.
bin_quality_flag <- function(tier = bin_quality_tier()) {
    if (tier == "hq") "mimag_hq" else "mimag_medium"
}

# Filter a bin table to the active tier. Coerces the flag from character
# first: read_csv2/read.csv2 bring logicals back as "TRUE"/"FALSE" strings,
# and a character column is truthy for every row, which would silently apply
# no filter at all.
filter_bin_quality <- function(df, tier = bin_quality_tier(), quiet = FALSE) {
    flag <- bin_quality_flag(tier)
    if (!flag %in% names(df)) {
        stop(sprintf(paste0("'%s' not in the bin table — re-run ",
                            "scripts/1_helius/1_annotation/1_bin_quality_taxonomy_helius.R, ",
                            "which writes both tier flags."), flag))
    }
    keep <- as.logical(as.character(df[[flag]]))
    keep[is.na(keep)] <- FALSE
    if (!quiet) {
        cat(sprintf("Bin-quality tier: %s (%s) — %d of %d bins\n",
                    toupper(tier), flag, sum(keep), nrow(df)))
    }
    df[keep, , drop = FALSE]
}
