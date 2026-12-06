# Omnipresent-gene filter — shared by the annotation and profiling layers
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# A gene carried by most bins in the catalogue cannot separate one taxon from
# another, so it adds rows to the gene-by-taxon tables and columns to the
# association panels without adding contrast. This file names those genes once
# so the annotation and profiling layers drop the same set; a list that drifted
# between layers would change results silently.
#
# THE CUT is bin prevalence among bins at the active quality tier, read off
# gene_prevalence.csv (scripts/1_helius/1_annotation/2_gene_prevalence_cooccurrence_helius.R,
# which is deliberately NOT filtered — it is the diagnostic the cut comes from,
# alongside gene_breadth_vs_evenness.pdf from script 8). The twelve families
# below run from murB at 0.94 down to opuBA at 0.32, and the next family down
# is nhaA at 0.21.
#
# WHAT EACH LAYER DOES WITH IT
#   annotation  genes_excluded in scripts 3, 4, 5, 6, 8, 9, 10
#   profiling   profile_gene_gate() in scripts/profile_detectors.R, so every
#               caller of that gate drops them without its own edit
# Five of the twelve were already unavailable to profiling before this filter:
# murB, trkH and ktrB are absent from the v9 profile matrix, and ktrA and opuBA
# are paralog_mixed. The filter removes galE, mscL, trkA, mazG, mscS, cspA and
# gor from that layer.
#
# CONSEQUENCES CALLERS HAVE TO HANDLE
# Three classes in gene_class_map lose every member: General stress (cspA,
# mazG, galE) and Mechanosensitive channels (mscL, mscS) in both layers.
# Potassium transport drops from five families to kdpA alone, and kdpA is the
# one potassium family whose phenotype correlation is NEGATIVE
# (rho_given_baselines -0.30 in data/refdb_v9_family_ranking.tsv), so a class
# row labelled "Potassium transport" now carries a family that predicts lower
# salt tolerance. Class-level scripts should label that row accordingly.
#
# Three of the twelve clear the phenotype null of 0.175 in
# data/refdb_v9_family_ranking.tsv: trkA +0.31, trkH +0.25 and mscL -0.18. mscL
# is one of only two negative markers in the panel. Any statement that the
# filtered panel is phenotype-informative has to be made without them.
#
# THE FILTER IS GLOBAL. Annotation, profiling and osmorich all score the
# narrowed panel, and core_genes() in gene_panel.R applies it directly so the
# code says so instead of inheriting it by accident.
#
# It was previously documented as exempting scripts/1_helius/3_osmorich/, which
# was not true in practice: the filter runs in annotation script 10, which
# writes saltgene_carriers_genus.csv, and every osmorich script reads its panel
# from that file. The osmorich layer was already scoring the filtered panel
# while the header said otherwise.
#
# CONSEQUENCE FOR THE CUTS. osmo_cuts() is no longer the Youden cut fitted on
# the reference genomes. On the narrowed panel the genus mechanism score runs
# 0-3 where the phenotype set runs 0-5, so the old >=3 cut selected 2 of 240
# genera; the positive-mode cut was refitted on the HELIUS distribution and
# carries no phenotype calibration. gene_panel.R states this at osmo_cuts().
#
# CONSEQUENCE FOR THE POTASSIUM SCRIPT. 15_potassium_panel_bp.R was built to
# test kdpA, ktrA and trkA as separate systems; the filter leaves kdpA alone.
# That script's premise is that near-universal K+ carriage is uninformative
# about osmotic adaptation and still informative about blood pressure, which is
# the opposite of the reason the filter drops a family. The script reports the
# gap and runs on what remains.

omnipresent_genes <- c(
    "murB",   # 0.94  housekeeping
    "galE",   # 0.92  housekeeping
    "mscL",   # 0.81  phenotype -0.18
    "trkA",   # 0.80  phenotype +0.31
    "trkH",   # 0.75  phenotype +0.25
    "mazG",   # 0.71
    "ktrB",   # 0.56
    "ktrA",   # 0.53
    "mscS",   # 0.48
    "cspA",   # 0.42
    "gor",    # 0.39
    "opuBA"   # 0.32
)

# Housekeeping families that double as negative controls. The filter removes
# them from every analysis panel; a script that needs one as a control has to
# carry it explicitly, outside the panel, as
# scripts/1_helius/2_profiling/8b_saltgenes_lipid_robustness_helius.R does.
# EMPTY ON PURPOSE. galE and murB were listed here as negative controls on the
# reading that they are housekeeping. They are not: galE, murB and mazG are in
# the panel because the galE/murB/mazG combination is reported to induce
# osmoadaptation, so they are exposures with a hypothesised role and cannot
# serve as the comparator that proves the panel's signal is not osmoadaptation.
# Their omnipresence is still a good reason to drop them from the discriminating
# panel above; it is not a reason to treat them as inert.
#
# The controls are now quantities, in scripts/genome_size_controls.R: community
# average genome size, and per-participant bin count, completeness and genome
# size. They have the property this list needed and the genes never had.
omnipresent_negative_controls <- character(0)
