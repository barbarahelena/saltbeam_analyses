# Shared osmoadaptation gene panel definition for scripts/1_helius/3_osmorich/
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Every script in this folder sources this file instead of redefining the panel
# — a deliberate departure from the "every script stands alone" convention, for
# the same reason 1_bin_quality_taxonomy_helius.R makes one: a panel that drifted
# between scripts would change results silently.
#
# CORE = machinery that is specifically osmoadaptive — compatible solutes
# (glycine betaine, trehalose, ectoine) and ion handling (K+ transport, Na+/H+
# antiport). Glutathione and General stress are redox and generic stress
# responses; osmotic shock induces them, but so does much else, so a hit there
# is not evidence about salt.
#
# NO GENE HERE IS A HOUSEKEEPING CONTROL.
# galE and murB were flagged housekeeping and galE was used as the negative
# control in the profiling layer. That was a mistake: galE, murB and mazG are
# in this panel because the galE/murB/mazG combination is reported to induce
# osmoadaptation, so they are exposures with a hypothesised role, not inert
# comparators. They stay in the panel and are no longer excluded from the
# looser definition. The control variables are now genome size and assembly
# quality — see scripts/genome_size_controls.R.
#
# Classes follow 6_saltgenes_class_helius_heatmap_ethnicity.R.

# Cohort switch for the HELIUS layer (SALTBEAM_HELIUS_COHORT). Sourced here so
# every osmorich script has apply_cohort() and cohort_out() available; it
# filters nothing until a script calls them.
source("scripts/helius_cohort.R")

# The omnipresent-gene filter is global: core_genes() and full_genes() below
# apply it, so every osmorich script scores the same panel as the other layers.
source("scripts/omnipresent_genes.R")

gene_class_map <- tibble::tribble(
    ~gene,              ~class,                        ~core,
    "betA",             "Glycine betaine synthesis",   TRUE,
    "betB",             "Glycine betaine synthesis",   TRUE,
    "opuBA",            "Glycine betaine synthesis",   TRUE,
    "opuBB",            "Glycine betaine synthesis",   TRUE,
    "opuBC",            "Glycine betaine synthesis",   TRUE,
    "opuAA",            "Glycine betaine transport",   TRUE,
    "opuAB",            "Glycine betaine transport",   TRUE,
    "opuAC",            "Glycine betaine transport",   TRUE,
    "opuCA",            "Glycine betaine transport",   TRUE,
    "opuCB",            "Glycine betaine transport",   TRUE,
    "opuCC",            "Glycine betaine transport",   TRUE,
    "betL",             "Glycine betaine transport",   TRUE,
    "proX",             "Glycine betaine transport",   TRUE,
    "proP",             "Compatible-solute transport", TRUE,
    "otsA",             "Trehalose",                   TRUE,
    "otsB",             "Trehalose",                   TRUE,
    "otsA_otsB_fused",  "Trehalose",                   TRUE,
    "ectA",             "Ectoine",                     TRUE,
    "ectB",             "Ectoine",                     TRUE,
    "ectC",             "Ectoine",                     TRUE,
    "trkA",             "Potassium transport",         TRUE,
    "trkH",             "Potassium transport",         TRUE,
    "ktrA",             "Potassium transport",         TRUE,
    "ktrB",             "Potassium transport",         TRUE,
    "ktrD",             "Potassium transport",         TRUE,
    "kdpA",             "Potassium transport",         TRUE,
    "mrpA",             "Na+/H+ antiport",             TRUE,
    "mrpA_mrpB_fused",  "Na+/H+ antiport",             TRUE,
    "mrpB",             "Na+/H+ antiport",             TRUE,
    "mrpC",             "Na+/H+ antiport",             TRUE,
    "mrpD",             "Na+/H+ antiport",             TRUE,
    "mrpE",             "Na+/H+ antiport",             TRUE,
    "mrpF",             "Na+/H+ antiport",             TRUE,
    "mrpG",             "Na+/H+ antiport",             TRUE,
    "nhaA",             "Na+/H+ antiport",             TRUE,
    "mscL",             "Mechanosensitive channels",   TRUE,
    "mscS",             "Mechanosensitive channels",   TRUE,
    "gshA",             "Glutathione",                 FALSE,
    "gshB",             "Glutathione",                 FALSE,
    "gshF",             "Glutathione",                 FALSE,
    "gor",              "Glutathione",                 FALSE,
    "cspA",             "General stress",              FALSE,
    "mazG",             "General stress",              FALSE,
    "galE",             "General stress",              FALSE
)

# Kept as an empty vector, not deleted: several scripts and the carrier
# catalogue still take a housekeeping set as input, and the honest value of
# that set is none.
housekeeping_genes <- character(0)

# THE OMNIPRESENT FILTER IS APPLIED HERE, GLOBALLY.
# It is applied in code, not inherited from whichever input file a caller
# happens to read. Both definitions below drop the families in
# scripts/omnipresent_genes.R, so the osmorich layer scores the same narrowed
# panel as annotation and profiling. Pass drop_omnipresent = FALSE for a
# sensitivity run on the unfiltered panel.
core_genes <- function(genes_available, drop_omnipresent = TRUE) {
    g <- intersect(genes_available,
                   gene_class_map$gene[gene_class_map$core &
                                           !gene_class_map$gene %in% housekeeping_genes])
    if (drop_omnipresent) g <- setdiff(g, omnipresent_genes)
    g
}

# the previous, looser definition — everything non-housekeeping — kept so each
# script can report what tightening changed
full_genes <- function(genes_available, drop_omnipresent = TRUE) {
    g <- setdiff(genes_available, housekeeping_genes)
    if (drop_omnipresent) g <- setdiff(g, omnipresent_genes)
    g
}

report_panel <- function(genes_available) {
    cg <- core_genes(genes_available); fg <- full_genes(genes_available)
    cat(sprintf("Gene panel: core %d of %d non-housekeeping; dropped as non-core: %s\n",
                length(cg), length(fg), paste(sort(setdiff(fg, cg)), collapse = ", ")))
    invisible(list(core = cg, full = fg))
}

# ── Genus scoring ─────────────────────────────────────────────────────────────
# Score = DISTINCT osmoadaptation mechanisms a genus carries, SIGNED by whether
# each mechanism actually predicts measured salt tolerance. Collapsing to
# mechanisms is unchanged and still matters: seven mrp subunits are one
# mechanism, not seven. What is new is the sign.
#
# WHY SIGNED. The refdb v9 phenotype validation scores 6,336 BacDive genomes
# with a measured maximum NaCl growth concentration against per-family presence
# (data/refdb_v9_family_ranking.tsv). Its rho_given_baselines column is signed,
# and two core families clear the null threshold in the NEGATIVE direction:
#
#   kdpA  -0.30   high-affinity K+ ATPase, induced under K+ limitation
#   mscL  -0.18   mechanosensitive channel, the osmotic-downshift release valve
#
# Carrying them predicts LOWER salt tolerance. The previous score added them as
# evidence for osmotolerance, so it summed terms of opposite meaning. Measured
# against NaCl tolerance on held-out genera (20 random half-splits of genera,
# AUC for growth above 5% NaCl):
#
#   signed mechanism score    AUC 0.731 [0.686, 0.768]   spearman +0.50
#   old unsigned class count  AUC 0.517 [0.494, 0.540]   spearman +0.09
#
# The old score is essentially at chance on the measured phenotype. The 0.705
# previously quoted here came from benchmarking against CLASS BREADTH among
# genera of known osmotolerance — a proxy built from the same annotation layer
# it was scoring, which flattered it badly. That comparison is withdrawn.
#
# A class may hold families of both signs, so classes are grouped by (class,
# sign), not class alone: without that, kdpA is absorbed into "Potassium
# transport" beside trkA and its signal disappears. Families whose |rho| does
# not clear the null are dropped as uninformative, which removes Trehalose and
# Compatible-solute transport from the score entirely.
#
# THRESHOLD comes from the null panels, not from judgment:
# data/refdb_v9_null_panels.tsv holds 1,000 prevalence-matched and 1,000
# unconstrained random panels; the unconstrained 95th percentile of partial rho
# is 0.175, and that is the bar a family must clear in either direction.
#
# STILL NOT adjusted for genome size — that adjustment ranks Escherichia as
# osmosensitive, because genome size is on the causal path, not a confounder.
#
# TRANSFERABILITY CAVEAT. The phenotype set has median nacl_max_pct of 5% and a
# tail to 55%; seawater is ~3.5% and the colon is well under 1%. These weights
# were fit on a halophile-weighted gradient that barely overlaps the gut's
# range. Treat the sign of a family as transferable and its magnitude as not.
# Within-genus signal is near zero for every family (best: betL 0.11), so this
# score is substantially a between-genus phylogenetic contrast, not a
# mechanistic predictor of any single strain.
#
# WHY THE DEFAULT IS POSITIVES-ONLY, NOT SIGNED.
# Subtracting the negative mechanisms wins on the reference phenotype (AUC
# 0.731 vs 0.663 on held-out genera) but it contradicts the same data it was
# fit on. Enterobacter carries kdpA and mscL in 100% of its reference genomes
# and has a median nacl_max_pct of 8% against an overall median of 5% — it is
# genuinely salt-tolerant. The signed score demotes Escherichia, Klebsiella and
# Enterobacter from the top of the ranking to 1, which is exactly the
# positive-control group whose correct placement is the score's own evidence of
# validity. The negative coefficients are between-genus contrasts
# (within_genus_r is ~0 for every family), so applying them as per-genome
# penalties misreads tolerant organisms that happen to carry the markers.
#
# Only 20 of 240 HELIUS classifiable genera (8.3%) appear in the phenotype
# reference set, so every weight here is extrapolated to taxa it never saw.
# That is another reason to keep the arithmetic conservative: positives count,
# negatives are reported but do not subtract.
#
# Set SALTBEAM_OSMO_SCORE=signed to subtract them as a sensitivity analysis.
#
# Cuts, from Youden's J on measured NaCl tolerance:
#   positive mode  refitted on the HELIUS score distribution (see osmo_cuts);
#                  the Youden cut of >=3 does not transfer across scales
#   signed mode    J peaks at >=2 (0.312, with >=3 at 0.310); sensitive <=0,
#                  which the signed scale can afford because a genome scores
#                  <=0 by carrying negative markers, not by carrying nothing
phenotype_ranking_path <- "data/refdb_v9_family_ranking.tsv"
phenotype_null_path    <- "data/refdb_v9_null_panels.tsv"

# "positive" (default) or "signed"; override with SALTBEAM_OSMO_SCORE.
osmo_score_mode <- function() {
    m <- tolower(trimws(Sys.getenv("SALTBEAM_OSMO_SCORE", "positive")))
    if (!nzchar(m)) m <- "positive"
    if (!m %in% c("positive", "signed")) {
        stop(sprintf("SALTBEAM_OSMO_SCORE must be 'positive' or 'signed', got '%s'", m))
    }
    m
}

# THE POSITIVE-MODE CUT WAS REFITTED, AND WHY.
# Youden's J on the reference genomes still peaks at >=3 (J = 0.235, against
# 0.212 at >=4 and 0.177 at >=2), so the old cut is right for the data it was
# fitted on. It does not transfer to HELIUS, because the two scores live on
# different scales:
#
#   BacDive genomes   score 0-5, 65% at >=3   (per-genome gene presence)
#   HELIUS genera     score 0-3, 76% at 0     (>=50% of a genus's HQ bins)
#
# The genus score needs a family in at least half a genus's bins, and gut
# genera carry fewer of these families than a halophile-weighted reference set,
# so >=3 selected 2 of 240 genera and <=1 selected 221. That left
# 6_osmoresistant_taxa_bp.R with no contrast to compute among the taxa abundant
# enough to test.
#
# Refitted on the HELIUS distribution so both arms are populated:
#   resistant  >=2   19 genera
#   sensitive   =0   183 genera
#   middle       1   38 genera
#
# This is a cut chosen on the exposure's own distribution, not on measured
# tolerance, so it carries none of the phenotype calibration the old one did.
# Script 11's specification curve varies the cut for exactly this reason.
osmo_cuts <- function(mode = osmo_score_mode()) {
    if (mode == "signed") list(resistant = 2, sensitive = 0)
    else                  list(resistant = 2, sensitive = 0)
}

# 95th percentile of partial rho across 1,000 unconstrained random panels.
phenotype_null_threshold <- function(path = phenotype_null_path) {
    np <- utils::read.delim(path, stringsAsFactors = FALSE)
    as.numeric(stats::quantile(np$partial[np$kind == "unconstrained"],
                               0.95, na.rm = TRUE))
}

# Core panel families that clear the null, with their phenotype sign and class.
gene_phenotype_sign <- function(ranking_path = phenotype_ranking_path,
                                null_path = phenotype_null_path,
                                drop_omnipresent = TRUE) {
    p95 <- phenotype_null_threshold(null_path)
    # The omnipresent filter applies here too, so the scored panel is the same
    # set core_genes() returns. It costs three families that clear the null —
    # trkA +0.31, trkH +0.25 and mscL -0.18, the last being one of only two
    # negative phenotype markers — so the surviving panel is positives-heavy by
    # construction, and the signed mode has only kdpA left to subtract.
    keep <- gene_class_map %>% dplyr::filter(core)
    if (drop_omnipresent) keep <- keep %>% dplyr::filter(!gene %in% omnipresent_genes)
    utils::read.delim(ranking_path, stringsAsFactors = FALSE) %>%
        dplyr::transmute(gene = family, rho = rho_given_baselines) %>%
        dplyr::inner_join(keep %>% dplyr::select(gene, class), by = "gene") %>%
        dplyr::mutate(sign = dplyr::case_when(rho >  p95 ~ "pos",
                                              rho < -p95 ~ "neg",
                                              TRUE       ~ "none"))
}

report_phenotype_panel <- function(genes_available = NULL) {
    s <- gene_phenotype_sign()
    if (!is.null(genes_available)) s <- dplyr::filter(s, gene %in% genes_available)
    cat(sprintf("Phenotype-signed panel (null p95 = %.3f): %d positive, %d negative, %d uninformative\n",
                phenotype_null_threshold(),
                sum(s$sign == "pos"), sum(s$sign == "neg"), sum(s$sign == "none")))
    cat(sprintf("  negative (carrying these predicts LOWER tolerance): %s\n",
                paste(s$gene[s$sign == "neg"], collapse = ", ")))
    cat(sprintf("  dropped as uninformative: %s\n",
                paste(s$gene[s$sign == "none"], collapse = ", ")))
    invisible(s)
}

# ── Restricting the panel to families that track dietary sodium ───────────────
# A third way to choose which families count, beside "core" and "phenotype-
# signed": keep only the families whose read abundance moves with sodium intake
# in these same participants. The estimates come from
# 7_saltgenes_diet_helius_baseline.R, which regresses log RPM on energy-adjusted
# FFQ sodium (mg/1000 kcal) with age, sex, ethnicity, BMI and total energy.
#
# require_sign_agreement keeps a family only when its sodium direction matches
# its phenotype sign: a positive phenotype marker has to go UP with sodium and a
# negative one DOWN. Without that, kdpA and mscL enter on a positive sodium
# slope while the BacDive phenotype scores both negative, and ectB enters on a
# negative slope while the phenotype scores it positive.
#
# The set is small. Of the 22 families the phenotype score uses, 13 appear in
# the read panel at all (the other 9 are gated out or below the prevalence
# floor), 6 reach nominal p < 0.05, 3 of those agree in sign, and 1 (kdpA)
# survives FDR. Scores built on it run 0-1, so a cut written for the full panel
# leaves one arm empty; callers pass their own.
diet_results_path <-
    "results/1_helius/2_profiling/saltgenes_diet_helius_baseline/lm_diet_saltgenes_all_results.csv"

sodium_associated_genes <- function(genes_available = NULL,
                                    alpha = 0.05,
                                    p_col = c("pval", "qval"),
                                    require_sign_agreement = TRUE,
                                    which_model = "adjusted",
                                    path = diet_results_path) {
    p_col <- match.arg(p_col)
    if (!file.exists(path)) {
        stop(sprintf(paste("No diet results at %s — run",
                           "scripts/1_helius/2_profiling/7_saltgenes_diet_helius_baseline.R",
                           "first; the sodium panel is defined from its output."), path))
    }
    sod <- utils::read.csv2(path, stringsAsFactors = FALSE)
    sod <- sod[sod$exposure == "sodium_d" & sod$outcome_type == "gene" &
                   sod$model == which_model, ]
    if (nrow(sod) == 0) stop("No sodium_d gene rows in the diet results")
    sod$estimate <- as.numeric(sod$estimate)
    sod$pval     <- as.numeric(sod$pval)
    sod$qval     <- as.numeric(sod$qval)

    out <- gene_phenotype_sign() %>%
        dplyr::filter(sign != "none") %>%
        dplyr::inner_join(sod[, c("gene", "estimate", "pval", "qval")],
                          by = "gene")
    out <- out[out[[p_col]] < alpha, ]
    if (require_sign_agreement) {
        out <- out %>% dplyr::filter((sign == "pos" & estimate > 0) |
                                         (sign == "neg" & estimate < 0))
    }
    g <- out$gene
    if (!is.null(genes_available)) g <- intersect(g, genes_available)
    g
}

report_sodium_panel <- function(genes_available = NULL, ...) {
    s <- gene_phenotype_sign() %>% dplyr::filter(sign != "none")
    nom  <- sodium_associated_genes(genes_available, require_sign_agreement = FALSE, ...)
    agr  <- sodium_associated_genes(genes_available, require_sign_agreement = TRUE, ...)
    cat(sprintf("Sodium-associated panel: %d of %d phenotype-scored families reach the cut, %d agree in sign\n",
                length(nom), nrow(s), length(agr)))
    cat(sprintf("  kept: %s\n", paste(sort(agr), collapse = ", ")))
    cat(sprintf("  dropped for disagreeing in sign: %s\n",
                paste(sort(setdiff(nom, agr)), collapse = ", ")))
    invisible(agr)
}

score_genera_by_class <- function(carrier_csv) {
    car <- utils::read.csv2(carrier_csv, stringsAsFactors = FALSE)
    car$classifiable <- as.logical(as.character(car$classifiable))
    car$carrier      <- as.logical(as.character(car$carrier))

    sgn <- gene_phenotype_sign() %>% dplyr::filter(sign != "none")

    car %>%
        dplyr::filter(classifiable, gene %in% sgn$gene) %>%
        dplyr::left_join(sgn, by = "gene") %>%
        dplyr::group_by(taxon) %>%
        dplyr::summarise(
            n_pos_mech = dplyr::n_distinct(class[carrier & sign == "pos"]),
            n_neg_mech = dplyr::n_distinct(class[carrier & sign == "neg"]),
            n_families = sum(carrier),
            n_bins_cat = dplyr::first(n_bins),
            .groups = "drop") %>%
        dplyr::mutate(
            osmo_score_positive = n_pos_mech,
            osmo_score_signed   = n_pos_mech - n_neg_mech,
            osmo_score = if (osmo_score_mode() == "signed") osmo_score_signed
                         else osmo_score_positive,
            group = dplyr::case_when(
                osmo_score >= osmo_cuts()$resistant ~ "osmoresistant",
                osmo_score <= osmo_cuts()$sensitive ~ "osmosensitive",
                TRUE ~ "intermediate"))
}

# The previous unsigned class count, kept so every script can report what
# signing changed instead of asserting it.
score_genera_by_class_unsigned <- function(carrier_csv) {
    car <- utils::read.csv2(carrier_csv, stringsAsFactors = FALSE)
    car$classifiable <- as.logical(as.character(car$classifiable))
    car$carrier      <- as.logical(as.character(car$carrier))
    cores <- core_genes(unique(car$gene))
    car %>%
        dplyr::filter(classifiable, gene %in% cores) %>%
        dplyr::left_join(dplyr::select(gene_class_map, gene, class), by = "gene") %>%
        dplyr::group_by(taxon) %>%
        dplyr::summarise(osmo_score_unsigned = dplyr::n_distinct(class[carrier]),
                         .groups = "drop")
}
