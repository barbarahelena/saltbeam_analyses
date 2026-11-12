# Shared osmoadaptation gene panel definition for scripts/1_helius/3_osmorich/
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Every script in this folder sources this file rather than redefining the panel
# — a deliberate departure from the "every script stands alone" convention, for
# the same reason 1_bin_quality_taxonomy_helius.R makes one: a panel that drifted
# between scripts would change results silently.
#
# CORE = machinery that is specifically osmoadaptive — compatible solutes
# (glycine betaine, trehalose, ectoine) and ion handling (K+ transport, Na+/H+
# antiport). Glutathione and General stress are redox and generic stress
# responses; osmotic shock induces them, but so does much else, so a hit there
# is not evidence about salt. galE and murB stay flagged housekeeping.
#
# Classes follow 6_saltgenes_class_helius_heatmap_ethnicity.R.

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

housekeeping_genes <- c("galE", "murB")

# genes counted by the primary (core) definition, out of those actually present
core_genes <- function(genes_available) {
    intersect(genes_available,
              gene_class_map$gene[gene_class_map$core &
                                      !gene_class_map$gene %in% housekeeping_genes])
}

# the previous, looser definition — everything non-housekeeping — kept so each
# script can report what tightening changed
full_genes <- function(genes_available) setdiff(genes_available, housekeeping_genes)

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
# sign) rather than class alone: without that, kdpA is absorbed into "Potassium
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
# score is substantially a between-genus phylogenetic contrast rather than a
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
#   positive mode  J peaks at >=3 (0.235); sensitive <=1 leaves 2 as the
#                  excluded middle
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

osmo_cuts <- function(mode = osmo_score_mode()) {
    if (mode == "signed") list(resistant = 2, sensitive = 0)
    else                  list(resistant = 3, sensitive = 1)
}

# 95th percentile of partial rho across 1,000 unconstrained random panels.
phenotype_null_threshold <- function(path = phenotype_null_path) {
    np <- utils::read.delim(path, stringsAsFactors = FALSE)
    as.numeric(stats::quantile(np$partial[np$kind == "unconstrained"],
                               0.95, na.rm = TRUE))
}

# Core panel families that clear the null, with their phenotype sign and class.
gene_phenotype_sign <- function(ranking_path = phenotype_ranking_path,
                                null_path = phenotype_null_path) {
    p95 <- phenotype_null_threshold(null_path)
    utils::read.delim(ranking_path, stringsAsFactors = FALSE) %>%
        dplyr::transmute(gene = family, rho = rho_given_baselines) %>%
        dplyr::inner_join(gene_class_map %>% dplyr::filter(core) %>%
                              dplyr::select(gene, class), by = "gene") %>%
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
# signing changed rather than asserting it.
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
