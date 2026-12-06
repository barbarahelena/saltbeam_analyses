# Bin depth response to salt condition + meta-analysis taxon matching — assembly set
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Continues scripts/2_trials/4_annotation/4_saltgenes_assembly.R (gene prevalence,
# co-occurrence, and taxonomy carriers — descriptive gene-panel profiling).
# This script re-derives the same base gene/taxonomy tables independently
# (same convention as scripts/2_trials/4_annotation/4a_linda_species_assembly.R) rather
# than depending on that script's in-memory objects.
#
# Section 1: Bin depth response to salt condition — data prep + per-gene tests
# Section 2: Assemblies matching meta-analysis taxa (gene + class heatmaps)
# Section 3: Depth response — classes, top genes, and meta-analysis validation

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggrepel)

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

out_dir <- "results/2_trials/combined/saltgenes_assembly"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# DATA LOADING — same as scripts/2_trials/4_annotation/4_saltgenes_assembly.R Sections 1-4
# ══════════════════════════════════════════════════════════════════════════════

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built the counts: v11 for SALT-3 and
# BEAM, read as the 31 units v11 reports (read_annotate_units()).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
use_annotate_refdb("v11")
genes_excluded <- character(0)

read_gene_assembly <- function(cohort, study_name) {
    read_annotate_units(cohort) %>%
        pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
        filter(!gene %in% genes_excluded) %>%
        mutate(study = study_name)
}

genes_salt <- read_gene_assembly("SALT", "SALT3")
genes_beam <- read_gene_assembly("BEAM", "BEAM")

df_long <- bind_rows(genes_salt, genes_beam) %>%
    mutate(present = value > 0)

tax_ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")

read_taxonomy <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        transmute(
            bin_id = str_remove(user_genome, "\\.fa$"),
            study  = study_name,
            classification
        ) %>%
        separate(classification, into = tax_ranks, sep = ";", fill = "right", remove = TRUE) %>%
        mutate(across(all_of(tax_ranks), ~ na_if(str_remove(.x, "^[a-z]__"), "")))
}

tax_salt <- read_taxonomy("data/SALT/gtdbtk_dastool_bins.bac120.summary.tsv", "SALT3")
tax_beam <- read_taxonomy("data/BEAM/gtdbtk_summary.tsv", "BEAM")
taxonomy <- bind_rows(tax_salt, tax_beam)

df_long <- df_long %>% left_join(taxonomy, by = c("bin_id", "study"))

gene_cols  <- unique(df_long$gene)
core_genes <- setdiff(gene_cols, c("galE", "murB"))

cat(sprintf("Assemblies: %d total  |  Core salt genes: %d\n", n_distinct(paste(df_long$bin_id, df_long$study)), length(core_genes)))
report_detector_classes()

# Functional-class grouping of the full core gene panel (identical to
# scripts/2_trials/4_annotation/4_saltgenes_assembly.R). Glycine betaine is split by
# mechanism into two classes: "Glycine betaine synthesis" (betA, betB, and
# opuB — opuB feeds choline to betA/betB instead of importing betaine
# itself, so it belongs with the pathway it supplies) and "Glycine betaine
# transport" (opuA, opuC, betL, proX — ABC/BCCT systems that import
# preformed betaine/proline betaine directly, homologous to opuB but not
# part of a synthesis pathway). Trehalose, Glutathione, and Ectoine remain
# solute-named (this panel has no separate transport genes for those
# solutes to split out). "Compatible-solute transport" is reserved for proP,
# the one genuinely broad-specificity transporter in the panel (proline,
# glycine betaine, and more) that isn't tied to a single named solute.
# Ion-homeostasis genes are split into two classes, not one: Na+/H+
# antiport (mrpA-G, nhaA) is an active hyperosmotic/sodium-toxicity
# response, while mechanosensitive channels (mscL, mscS) are passive
# turgor-relief valves that fire on hypoosmotic shock — opposite-direction
# mechanisms that shouldn't be lumped. Potassium transport and a
# general-stress class (cspA, mazG, not osmolyte-specific) round out the
# panel.
gene_class_map <- tribble(
    ~gene,             ~class,
    "betA",            "Glycine betaine synthesis",
    "betB",            "Glycine betaine synthesis",
    "opuBA",           "Glycine betaine synthesis",
    "opuBB",           "Glycine betaine synthesis",
    "opuBC",           "Glycine betaine synthesis",
    "opuAA",           "Glycine betaine transport",
    "opuAB",           "Glycine betaine transport",
    "opu_permease",    "Glycine betaine transport",   # v11 group: opuAB + opuBB + opuCB
    "opuAC",           "Glycine betaine transport",
    "opuCA",           "Glycine betaine transport",
    "opuCB",           "Glycine betaine transport",
    "opuCC",           "Glycine betaine transport",
    "betL",            "Glycine betaine transport",
    "proX",            "Glycine betaine transport",
    "otsA",            "Trehalose",
    "otsB",            "Trehalose",
    "gshA",            "Glutathione",
    "gshB",            "Glutathione",
    "gshF",            "Glutathione",
    "gor",             "Glutathione",
    "ectA",            "Ectoine",
    "ectB",            "Ectoine",
    "ectC",            "Ectoine",
    "proP",            "Compatible-solute transport",
    "trkA",            "Potassium transport",
    "trkH",            "Potassium transport",
    "ktrA",            "Potassium transport",
    "ktrB",            "Potassium transport",
    "ktrD",            "Potassium transport",
    "kdpA",            "Potassium transport",
    "mrpA",            "Na+/H+ antiport",
    "mrpA_mrpB_fused", "Na+/H+ antiport",
    "mrpB",            "Na+/H+ antiport",
    "mrpC",            "Na+/H+ antiport",
    "mrpD",            "Na+/H+ antiport",
    "mrpE",            "Na+/H+ antiport",
    "mrpF",            "Na+/H+ antiport",
    "mrpG",            "Na+/H+ antiport",
    "nhaA",            "Na+/H+ antiport",
    "mscL",            "Mechanosensitive channels",
    "mscS",            "Mechanosensitive channels",
    "cspA",            "General stress",
    "mazG",            "General stress"
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: BIN DEPTH RESPONSE TO SALT CONDITION — DATA PREP & PER-GENE TESTS
# ══════════════════════════════════════════════════════════════════════════════
# bin_summary.tsv carries per-bin read depth at every sample in the study, but
# in practice each bin has non-missing depth at exactly one participant's
# samples (SALT-3: that participant's HSD + LSD; BEAM: V2 + V4 + V5) — the
# participant the bin was effectively assembled from. That gives every bin a
# built-in *paired*, within-participant high-vs-low-salt depth comparison,
# with no need to route through species-name matching (or the meta-analysis
# at all) to ask whether a genome's own abundance response to salt tracks its
# own gene content — directly addressing whether "more osmoadaptation genes"
# could just be an artefact of assembling from a salt-exposed cohort.
#
# Caveat: depth is taken as reported in bin_summary.tsv. If the two
# conditions' samples for a participant differ in total sequencing depth,
# that would shift log2FC_depth for all of that participant's bins together
# — this script does not have per-sample library size to correct for that.
#
# BEAM: Placebo group only, V2 (low) vs V4 (high) — same convention as
# 1a_linda_metaanalysis.R and 3_saltgenes_persample.R. V5 (washout) dropped.
#
# This section only computes the gene-level machinery (needed to filter the
# meta-analysis gene heatmap in Section 2 by depth-response effect size); the
# class-level forest plot, top-gene violin plot, and meta-analysis validation
# continue in Section 3, after Section 2 has built matched_bins.

read_bin_depth <- function(path, study_name) {
    df <- read_tsv(path, show_col_types = FALSE)
    depth_cols <- grep("^Depth ", names(df), value = TRUE)
    df %>%
        transmute(bin_id = str_remove(bin, "\\.fa$"), across(all_of(depth_cols), as.numeric)) %>%
        pivot_longer(-bin_id, names_to = "sample_raw", values_to = "depth") %>%
        filter(!is.na(depth)) %>%
        transmute(bin_id, study = study_name, sample_id = str_remove(sample_raw, "^Depth "), depth)
}

depth_salt <- read_bin_depth("data/SALT/bin_summary.tsv", "SALT3") %>%
    mutate(
        participant_id = str_remove(sample_id, "_(HSD|LSD)$"),
        salt_condition  = if_else(str_detect(sample_id, "HSD$"), "high", "low")
    )

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

depth_beam <- read_bin_depth("data/BEAM/bin_summary.tsv", "BEAM") %>%
    mutate(
        participant_id = str_remove(sample_id, "_V[0-9]+$"),
        salt_condition  = case_when(str_detect(sample_id, "V2$") ~ "low",
                                     str_detect(sample_id, "V4$") ~ "high",
                                     TRUE ~ NA_character_)
    ) %>%
    filter(participant_id %in% beam_placebo, !is.na(salt_condition))

cat(sprintf("\nBins with usable depth data: SALT3 %d  |  BEAM (placebo, V2/V4) %d\n",
            n_distinct(depth_salt$bin_id), n_distinct(depth_beam$bin_id)))

depth_long <- bind_rows(depth_salt, depth_beam)

# Per-bin pseudocount: half that bin's own smallest observed non-zero depth,
# instead of one constant shared across bins of very different typical depth.
bin_pseudo <- depth_long %>%
    filter(depth > 0) %>%
    group_by(bin_id) %>%
    summarise(depth_pseudo = min(depth) / 2, .groups = "drop")

depth_wide <- depth_long %>%
    select(bin_id, study, participant_id, salt_condition, depth) %>%
    pivot_wider(names_from = salt_condition, values_from = depth) %>%
    filter(!is.na(low), !is.na(high)) %>%
    left_join(bin_pseudo, by = "bin_id") %>%
    mutate(depth_pseudo = replace_na(depth_pseudo, min(bin_pseudo$depth_pseudo, na.rm = TRUE)),
           log2FC_depth = log2(high + depth_pseudo) - log2(low + depth_pseudo))

# ── Bin completeness (CheckM2, both studies) ────────────────────────────────────
# A shared MIMAG-style threshold (medium quality: >=50% complete) filters out
# low-quality bins that can otherwise dominate a small carrier/non-carrier
# comparison with unreliable depth or gene-content signal (e.g. an earlier
# gshF hit traced entirely to bins with unreliable/missing quality scores).
min_completeness <- 50

completeness_salt <- read_tsv("data/SALT/checkm2_quality_report.tsv", show_col_types = FALSE) %>%
    transmute(bin_id = Name, study = "SALT3", completeness = Completeness, contamination = Contamination)
completeness_beam <- read_tsv("data/BEAM/checkm2_summary.tsv", show_col_types = FALSE) %>%
    transmute(bin_id = Name, study = "BEAM", completeness = Completeness, contamination = Contamination)
bin_completeness <- bind_rows(completeness_salt, completeness_beam)

depth_wide <- depth_wide %>% left_join(bin_completeness, by = c("bin_id", "study"))

write.csv2(depth_wide, file.path(out_dir, "bin_depth_response.csv"), row.names = FALSE)
cat(sprintf("Saved bin_depth_response.csv — %d bins with paired low/high-salt depth\n", nrow(depth_wide)))

max_contamination <- 10

depth_wide_hq <- depth_wide %>%
    filter(!is.na(completeness), completeness >= min_completeness,
           !is.na(contamination), contamination < max_contamination)
cat(sprintf("Bins passing MIMAG medium-quality filter (>=%d%% complete, <%d%% contamination): %d / %d (%d dropped: %d unscoreable, %d failed threshold)\n",
            min_completeness, max_contamination, nrow(depth_wide_hq), nrow(depth_wide),
            nrow(depth_wide) - nrow(depth_wide_hq), sum(is.na(depth_wide$completeness) | is.na(depth_wide$contamination)),
            sum(!is.na(depth_wide$completeness) & !is.na(depth_wide$contamination) &
                (depth_wide$completeness < min_completeness | depth_wide$contamination >= max_contamination))))
cat("Correlation, per-gene tests, and meta-analysis depth validation below use only these high-quality bins.\n")

bin_core_count <- df_long %>%
    filter(gene %in% core_genes) %>%
    group_by(bin_id, study) %>%
    summarise(n_core_genes = sum(present), .groups = "drop")

depth_gene <- depth_wide_hq %>% inner_join(bin_core_count, by = c("bin_id", "study"))

# ── Total core-gene count vs depth response, across all bins ───────────────────
cor_test <- cor.test(depth_gene$n_core_genes, depth_gene$log2FC_depth, method = "spearman", exact = FALSE)
cat(sprintf("\nCore salt-gene count vs depth log2FC (high vs low salt), all bins (n=%d): Spearman rho = %.3f, p = %.4g\n",
            nrow(depth_gene), cor_test$estimate, cor_test$p.value))

p_gene_count_depth <- depth_gene %>%
    ggplot(aes(x = n_core_genes, y = log2FC_depth)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_jitter(aes(colour = study), width = 0.15, height = 0, alpha = 0.5, size = 1.3) +
    geom_smooth(method = "lm", colour = "black", linewidth = 0.6, se = TRUE) +
    scale_colour_manual(values = c("SALT3" = "#1F77B4FF", "BEAM" = "#FF7F0EFF"), name = "Study") +
    labs(x = "Core salt genes carried (count)", y = "Bin depth log2FC (high vs low salt)",
         title = "Core salt-gene count vs bin depth response to salt condition",
         caption = sprintf("Spearman rho = %.3f, p = %.4g, n = %d bins", cor_test$estimate, cor_test$p.value, nrow(depth_gene))) +
    theme_Publication()

ggsave(file.path(out_dir, "gene_count_vs_depth_response.pdf"), p_gene_count_depth,
       width = 7, height = 5.5, device = cairo_pdf)
cat("Saved: gene_count_vs_depth_response.pdf\n")

# ── Per-gene: depth response in carriers vs non-carriers ───────────────────────
min_n_gene <- 5
max_gene_prevalence <- 0.90  # exclude near-universal genes — too few non-carriers for a stable comparison

depth_gene_presence <- depth_wide_hq %>%
    inner_join(df_long %>% filter(gene %in% core_genes) %>% select(bin_id, study, gene, present),
               by = c("bin_id", "study"))

genes_not_universal <- depth_gene_presence %>%
    group_by(gene) %>%
    summarise(prevalence = mean(present), .groups = "drop") %>%
    filter(prevalence <= max_gene_prevalence) %>%
    pull(gene)

n_dropped_universal <- n_distinct(depth_gene_presence$gene) - length(genes_not_universal)
if (n_dropped_universal > 0) {
    cat(sprintf("Excluding %d near-universal gene(s) (>%.0f%% prevalence) from gene_depth_wilcoxon\n",
                n_dropped_universal, max_gene_prevalence * 100))
}

depth_gene_presence <- depth_gene_presence %>% filter(gene %in% genes_not_universal)

# Runs log2FC_depth ~ present (a linear regression, not Wilcoxon — coefficient
# is the mean depth-log2FC difference between carriers and non-carriers) per
# level of `item`, then a forest plot of the coefficients. BH correction is
# optional: for a small, hand-curated item set, treating it as one more
# battery of tests needing correction on top of the filtering is overly
# conservative — report raw p-values there instead.
run_depth_lm_forest <- function(bins, file_suffix, title_suffix, min_n = min_n_gene, apply_bh = TRUE) {
    lm_res <- bins %>%
        group_by(item) %>%
        group_modify(~ {
            n_present <- sum(.x$present); n_absent <- sum(!.x$present)
            if (n_present < min_n || n_absent < min_n) {
                return(tibble(n_present = n_present, n_absent = n_absent,
                               estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pval = NA_real_))
            }
            fit <- lm(log2FC_depth ~ present, data = .x)
            co  <- summary(fit)$coefficients
            ci  <- confint(fit)
            tibble(n_present = n_present, n_absent = n_absent,
                   estimate = unname(co["presentTRUE", "Estimate"]),
                   ci_low = unname(ci["presentTRUE", 1]), ci_high = unname(ci["presentTRUE", 2]),
                   pval = unname(co["presentTRUE", "Pr(>|t|)"]))
        }) %>%
        ungroup() %>%
        filter(!is.na(pval)) %>%
        arrange(pval)

    if (apply_bh) lm_res <- lm_res %>% mutate(qval = p.adjust(pval, method = "BH"))

    write.csv2(lm_res, file.path(out_dir, sprintf("gene_depth_lm%s.csv", file_suffix)), row.names = FALSE)
    if (apply_bh) {
        cat(sprintf("Saved gene_depth_lm%s.csv — %d tested (>=%d bins/group), %d significant (p<0.05), %d (q<0.05)\n",
                    file_suffix, nrow(lm_res), min_n, sum(lm_res$pval < 0.05), sum(lm_res$qval < 0.05)))
    } else {
        cat(sprintf("Saved gene_depth_lm%s.csv — %d tested (>=%d bins/group), %d significant (p<0.05, uncorrected)\n",
                    file_suffix, nrow(lm_res), min_n, sum(lm_res$pval < 0.05)))
    }

    if (nrow(lm_res) == 0) {
        message("  No items passed testing — skipping gene_depth_lm", file_suffix, ".pdf")
        return(invisible(lm_res))
    }

    sig_label <- if (apply_bh) "BH-adjusted\nsignificance" else ""
    sig_values <- if (apply_bh) c(`TRUE` = "q < 0.05", `FALSE` = "q >= 0.05") else c(`TRUE` = "p < 0.05", `FALSE` = "p >= 0.05")

    p <- lm_res %>%
        arrange(estimate) %>%
        mutate(item = factor(item, levels = item),
               sig = if (apply_bh) qval < 0.05 else pval < 0.05) %>%
        ggplot(aes(x = estimate, y = item)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_segment(aes(x = ci_low, xend = ci_high, yend = item), colour = "grey40", linewidth = 0.5) +
        geom_point(aes(shape = sig), size = 2.5, colour = "black") +
        scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = sig_values, name = sig_label) +
        labs(x = "Depth log2FC coefficient (carrier vs non-carrier)", y = "",
             title = paste0("Salt-gene carriage vs depth response", title_suffix)) +
        theme_Publication()

    ggsave(file.path(out_dir, sprintf("gene_depth_lm%s.pdf", file_suffix)), p,
           width = 8, height = max(3, 0.3 * nrow(lm_res) + 1.5), device = cairo_pdf)
    cat(sprintf("Saved: gene_depth_lm%s.pdf\n", file_suffix))

    invisible(lm_res)
}

lm_by_gene <- run_depth_lm_forest(depth_gene_presence %>% rename(item = gene), "", "")

# ── Same test, uncorrected, with a higher minimum carrier count ────────────────
min_n_gene_relaxed <- 10

lm_by_gene_relaxed <- run_depth_lm_forest(
    depth_gene_presence %>% rename(item = gene), "_uncorrected", " (uncorrected, >=10 bins/group)",
    min_n = min_n_gene_relaxed, apply_bh = FALSE
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: ASSEMBLIES MATCHING META-ANALYSIS TAXA
# ══════════════════════════════════════════════════════════════════════════════
# Pulls in every assembly whose GTDB-Tk taxonomy matches one of the species
# shown in the combined-cohort meta-analysis summary forest plot
# (scripts/2_trials/2_composition/1a_linda_metaanalysis.R, PRIMARY model, pval < 0.05 —
# the same filter used to build linda_metaanalysis_forestplot_summary.pdf),
# then maps which salt genes those assemblies carry.
#
# MetaPhlAn (meta-analysis) and GTDB-Tk (this script) use different species
# nomenclatures, so an exact species-string match is unreliable in general.
# Matching is tiered:
#   "species" — GTDB-Tk species matches the meta-analysis species after
#               normalising underscores/case and stripping GTDB polyphyly
#               suffixes (e.g. "salivarius_D" -> "salivarius"). Strips any
#               standalone single-letter token, not just a trailing one —
#               the split marker can land on the genus half of a two-word
#               species string too (e.g. "Alistipes_A hominis" -> underscore
#               becomes a space, leaving "alistipes a hominis"; a
#               trailing-only strip would miss that middle "a" and never
#               match "Alistipes hominis").
#   "genus"   — falls back to genus agreement (also stripping GTDB's
#               polyphyletic-split suffix, e.g. "Alistipes_A" -> "Alistipes")
#               when no species-level assembly is available for that taxon
# A bin that matches on species tier is not duplicated on genus tier.

norm_genus <- function(x) str_to_lower(str_remove(x, "_[A-Za-z]+$"))
norm_species <- function(x) {
    x %>%
        str_replace_all("_", " ") %>%
        str_to_lower() %>%
        str_remove_all("\\b[a-z]\\b") %>%
        str_squish()
}

meta_primary <- read_csv2("results/2_trials/combined/combined/linda_metaanalysis.csv", show_col_types = FALSE)

targets <- meta_primary %>%
    filter(pval < 0.05) %>%
    transmute(
        target_tax    = Tax,
        target_genus  = str_to_lower(word(Tax, 1)),
        target_species = norm_species(Tax),
        pooled_log2FC, pval, qval
    )

cat(sprintf("\nMeta-analysis summary forest plot taxa (PRIMARY, p<0.05): %d species\n", nrow(targets)))

tax_norm <- taxonomy %>%
    mutate(genus_norm = norm_genus(genus), species_norm = norm_species(species))

match_species <- tax_norm %>%
    filter(!is.na(species_norm)) %>%
    inner_join(targets %>% select(target_tax, species_norm = target_species, pooled_log2FC, pval, qval),
               by = "species_norm") %>%
    mutate(match_level = "species")

# Genus fallback is per TARGET, not per bin: a target only uses genus-tier
# matches if it has zero species-level assemblies. Otherwise other species
# sharing that genus (e.g. Streptococcus thermophilus assemblies, for the
# Streptococcus salivarius target) would get pulled in alongside the real hits.
targets_with_species_match <- unique(match_species$target_tax)

match_genus <- tax_norm %>%
    filter(!is.na(genus_norm)) %>%
    inner_join(targets %>% select(target_tax, genus_norm = target_genus, pooled_log2FC, pval, qval),
               by = "genus_norm") %>%
    filter(!target_tax %in% targets_with_species_match) %>%
    mutate(match_level = "genus")

matched_bins <- bind_rows(match_species, match_genus) %>%
    mutate(match_level = factor(match_level, levels = c("species", "genus"))) %>%
    arrange(bin_id, study, target_tax, match_level) %>%
    distinct(bin_id, study, target_tax, .keep_all = TRUE) %>%
    mutate(match_level = as.character(match_level)) %>%
    add_count(target_tax, name = "n_assemblies_matched") %>%
    select(bin_id, study, target_tax, n_assemblies_matched, match_level, pooled_log2FC, pval, qval,
           domain, phylum, class, order, family, genus, species)

write.csv2(matched_bins, file.path(out_dir, "metaanalysis_matched_assemblies.csv"), row.names = FALSE)
cat(sprintf("Saved metaanalysis_matched_assemblies.csv — %d assemblies matched to %d/%d meta-analysis taxa (%d species-level, %d genus-level matches)\n",
            n_distinct(paste(matched_bins$bin_id, matched_bins$study)),
            n_distinct(matched_bins$target_tax), nrow(targets),
            sum(matched_bins$match_level == "species"), sum(matched_bins$match_level == "genus")))

unmatched_targets <- setdiff(targets$target_tax, matched_bins$target_tax)
if (length(unmatched_targets) > 0) {
    cat("  No matching assemblies for: ", paste(unmatched_targets, collapse = ", "), "\n")
}

# ── Gene carriage among matched assemblies ─────────────────────────────────────
# Builds the CSV + gene-clustered heatmap for a given set of matched bins.
# Genes are clustered by prevalence profile across the taxa shown, so
# co-occurring genes group together. Taxa stay ordered by meta-analysis
# effect size. genes_filter, when given, restricts which genes appear at all
# (used below to show only genes with a meaningful depth response — Section
# 1's gene_depth_lm_uncorrected results).
build_meta_gene_heatmap <- function(bins, file_suffix, title_suffix, genes_filter = NULL) {
    carriage_bins <- bins %>%
        select(bin_id, study, target_tax, pooled_log2FC, pval, qval) %>%
        left_join(df_long %>% select(bin_id, study, gene, present, value), by = c("bin_id", "study"))

    if (!is.null(genes_filter)) {
        carriage_bins <- carriage_bins %>% filter(gene %in% genes_filter)
    }

    carriage <- carriage_bins %>%
        group_by(target_tax, pooled_log2FC, pval, qval, gene) %>%
        summarise(n_assemblies = n(), n_present = sum(present),
                  prevalence = n_present / n_assemblies, mean_value = mean(value), .groups = "drop") %>%
        arrange(desc(pooled_log2FC), gene)

    write.csv2(carriage, file.path(out_dir, sprintf("metaanalysis_gene_carriage%s.csv", file_suffix)), row.names = FALSE)
    cat(sprintf("Saved metaanalysis_gene_carriage%s.csv — %d taxa\n", file_suffix, n_distinct(carriage$target_tax)))

    target_order <- carriage %>% distinct(target_tax, pooled_log2FC) %>% arrange(pooled_log2FC) %>% pull(target_tax)
    genes_present <- carriage %>% filter(n_present > 0) %>% pull(gene) %>% unique()

    prev_mat <- carriage %>%
        filter(gene %in% genes_present) %>%
        select(target_tax, gene, prevalence) %>%
        pivot_wider(names_from = gene, values_from = prevalence) %>%
        column_to_rownames("target_tax") %>%
        as.matrix()
    gene_order_present <- if (ncol(prev_mat) > 1) {
        colnames(prev_mat)[hclust(dist(t(prev_mat)), method = "average")$order]
    } else {
        colnames(prev_mat)
    }

    target_lab_lookup <- carriage %>% distinct(target_tax, n_assemblies) %>%
        mutate(target_lab = sprintf("%s (n=%d)", target_tax, n_assemblies))
    target_lab_order <- target_lab_lookup$target_lab[match(target_order, target_lab_lookup$target_tax)]
    target_lab_order <- target_lab_order[!is.na(target_lab_order)]

    p <- carriage %>%
        filter(gene %in% genes_present) %>%
        left_join(target_lab_lookup, by = c("target_tax", "n_assemblies")) %>%
        mutate(target_lab = factor(target_lab, levels = target_lab_order),
               gene = factor(gene, levels = gene_order_present),
               direction = if_else(pooled_log2FC > 0, "Higher\nhigh salt", "Higher\nlow salt")) %>%
        ggplot(aes(x = gene, y = target_lab, fill = prevalence)) +
        geom_tile(colour = "white") +
        scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1),
                             labels = scales::percent, name = "Assemblies\ncarrying gene") +
        guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                     title.position = "top")) +
        facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
        labs(x = "", y = "", title = paste0("Salt-gene carriage in assemblies matching meta-analysis taxa", title_suffix)) +
        theme_Publication() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              axis.text.y = element_text(face = "italic"),
              strip.text = element_text(size = rel(0.55)),
              panel.grid = element_blank())

    ggsave(file.path(out_dir, sprintf("metaanalysis_gene_heatmap%s.pdf", file_suffix)), p,
           width = 10, height = max(4, 0.4 * n_distinct(carriage$target_tax) + 2), device = cairo_pdf)
    cat(sprintf("Saved: metaanalysis_gene_heatmap%s.pdf\n", file_suffix))

    invisible(carriage)
}

# Restrict the meta-analysis gene heatmap to genes with a meaningful bin-level
# depth response — the uncorrected LM forest plot from Section 1
# (gene_depth_lm_uncorrected.pdf/csv): estimate > 0 (higher depth log2FC in
# carriers than non-carriers) with at least weak support (p < 0.2), so genes
# whose estimate merely scatters around zero don't fill the heatmap. This is a
# different question from prevalence or meta-analysis effect size: it screens
# the gene panel down to the ones whose own carriage tracks a genome's own
# salt response.
#
# Genes carried by >=90% of the matched assemblies are also dropped: they
# don't discriminate between taxa in the heatmap — every row lights up
# regardless of the taxon (a gene needs a real carrier/non-carrier contrast
# to be informative). Derived from the matched bins each run instead of
# hard-coded, since which genes are near-universal shifts with the annotation.
gene_depth_estimate_cutoff <- 0
gene_depth_p_cutoff        <- 0.2
max_matched_prevalence     <- 0.90

genes_too_prevalent <- matched_bins %>%
    distinct(bin_id, study) %>%
    inner_join(df_long %>% select(bin_id, study, gene, present), by = c("bin_id", "study")) %>%
    group_by(gene) %>%
    summarise(prevalence = mean(present), .groups = "drop") %>%
    filter(prevalence >= max_matched_prevalence) %>%
    pull(gene)

genes_high_depth_estimate <- lm_by_gene_relaxed %>%
    filter(estimate > gene_depth_estimate_cutoff, pval < gene_depth_p_cutoff,
           !item %in% genes_too_prevalent) %>%
    pull(item)

cat(sprintf("\nRestricting meta-analysis gene heatmap to %d/%d genes with depth-response estimate > %.1f and p < %.1f (gene_depth_lm_uncorrected.csv), excluding genes in >=%.0f%% of matched assemblies (%s): %s\n",
            length(genes_high_depth_estimate), n_distinct(lm_by_gene_relaxed$item), gene_depth_estimate_cutoff,
            gene_depth_p_cutoff, max_matched_prevalence * 100,
            if (length(genes_too_prevalent) > 0) paste(genes_too_prevalent, collapse = "/") else "none",
            paste(genes_high_depth_estimate, collapse = ", ")))

gene_meta_carriage <- build_meta_gene_heatmap(
    matched_bins, "", "",
    genes_filter = genes_high_depth_estimate
)

gene_meta_carriage_species <- build_meta_gene_heatmap(
    matched_bins %>% filter(match_level == "species"),
    "_species_only", " (species-level matches only)",
    genes_filter = genes_high_depth_estimate
)

# ── Class carriage among matched assemblies ─────────────────────────────────────
# Same structure as build_meta_gene_heatmap above, but genes are first
# collapsed into their functional class (gene_class_map, above) — a bin
# counts as a class carrier if it has >=1 gene from that class. Fewer, denser
# columns than the gene-level heatmap, useful for reading off which broad
# osmoadaptation strategies these taxa actually rely on. Not restricted by
# depth-response estimate — that filter is gene-specific and doesn't map
# cleanly onto a whole functional class.
build_meta_class_heatmap <- function(bins, file_suffix, title_suffix) {
    carriage <- bins %>%
        select(bin_id, study, target_tax, pooled_log2FC, pval, qval) %>%
        left_join(df_long %>% select(bin_id, study, gene, present), by = c("bin_id", "study")) %>%
        inner_join(gene_class_map, by = "gene") %>%
        group_by(bin_id, study, target_tax, pooled_log2FC, pval, qval, class) %>%
        summarise(present = any(present), .groups = "drop") %>%
        group_by(target_tax, pooled_log2FC, pval, qval, class) %>%
        summarise(n_assemblies = n(), n_present = sum(present),
                  prevalence = n_present / n_assemblies, .groups = "drop") %>%
        arrange(desc(pooled_log2FC), class)

    write.csv2(carriage, file.path(out_dir, sprintf("metaanalysis_class_carriage%s.csv", file_suffix)), row.names = FALSE)
    cat(sprintf("Saved metaanalysis_class_carriage%s.csv — %d taxa\n", file_suffix, n_distinct(carriage$target_tax)))

    target_order <- carriage %>% distinct(target_tax, pooled_log2FC) %>% arrange(pooled_log2FC) %>% pull(target_tax)
    classes_present <- carriage %>% filter(n_present > 0) %>% pull(class) %>% unique()

    prev_mat <- carriage %>%
        filter(class %in% classes_present) %>%
        select(target_tax, class, prevalence) %>%
        pivot_wider(names_from = class, values_from = prevalence) %>%
        column_to_rownames("target_tax") %>%
        as.matrix()
    class_order_present <- if (ncol(prev_mat) > 1) {
        colnames(prev_mat)[hclust(dist(t(prev_mat)), method = "average")$order]
    } else {
        colnames(prev_mat)
    }

    target_lab_lookup <- carriage %>% distinct(target_tax, n_assemblies) %>%
        mutate(target_lab = sprintf("%s (n=%d)", target_tax, n_assemblies))
    target_lab_order <- target_lab_lookup$target_lab[match(target_order, target_lab_lookup$target_tax)]
    target_lab_order <- target_lab_order[!is.na(target_lab_order)]

    class_wrap_order <- str_wrap(class_order_present, width = 16)

    p <- carriage %>%
        filter(class %in% classes_present) %>%
        left_join(target_lab_lookup, by = c("target_tax", "n_assemblies")) %>%
        mutate(target_lab = factor(target_lab, levels = target_lab_order),
               class = factor(str_wrap(class, width = 16), levels = class_wrap_order),
               direction = if_else(pooled_log2FC > 0, "Higher\nhigh salt", "Higher\nlow salt")) %>%
        ggplot(aes(x = class, y = target_lab, fill = prevalence)) +
        geom_tile(colour = "white") +
        scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"), limits = c(0, 1),
                             labels = scales::percent, name = "Assemblies\ncarrying class") +
        guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                     title.position = "top")) +
        facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
        labs(x = "", y = "", title = paste0("Salt-gene-class carriage in assemblies matching meta-analysis taxa", title_suffix)) +
        theme_Publication() +
        theme(axis.text.x = element_text(size = rel(0.75)),
              axis.text.y = element_text(face = "italic"),
              strip.text = element_text(size = rel(0.7)),
              panel.grid = element_blank())

    ggsave(file.path(out_dir, sprintf("metaanalysis_class_heatmap%s.pdf", file_suffix)), p,
           width = 14, height = max(5, 0.5 * n_distinct(carriage$target_tax) + 2.5), device = cairo_pdf)
    cat(sprintf("Saved: metaanalysis_class_heatmap%s.pdf\n", file_suffix))

    invisible(carriage)
}

class_meta_carriage <- build_meta_class_heatmap(matched_bins, "", "")

class_meta_carriage_species <- build_meta_class_heatmap(
    matched_bins %>% filter(match_level == "species"),
    "_species_only", " (species-level matches only)"
)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: DEPTH RESPONSE — CLASSES, TOP GENES, AND META-ANALYSIS VALIDATION
# ══════════════════════════════════════════════════════════════════════════════

# ── Violin plots: top 10 genes by depth response ────────────────────────────────
# The 10 highest LM coefficients in the uncorrected forest plot above.
top10_genes <- lm_by_gene_relaxed %>% arrange(desc(estimate)) %>% slice_head(n = 10) %>% pull(item)

carrier_colours <- c("Non-carrier" = "grey70", "Carrier" = "#08306B")

# p-values reuse the linear regression already computed above (min_n=10 run)
# instead of recomputing, so the label matches the forest plot exactly.
gene_violin_lab <- lm_by_gene_relaxed %>%
    filter(item %in% top10_genes) %>%
    mutate(gene_lab = sprintf("%s (n=%d vs %d, p=%.3f)", item, n_present, n_absent, pval)) %>%
    select(gene = item, gene_lab)
gene_lab_order <- gene_violin_lab$gene_lab[match(top10_genes, gene_violin_lab$gene)]

p_violin_top10 <- depth_gene_presence %>%
    filter(gene %in% top10_genes) %>%
    left_join(gene_violin_lab, by = "gene") %>%
    mutate(gene_lab = factor(gene_lab, levels = gene_lab_order),
           carrier = factor(if_else(present, "Carrier", "Non-carrier"), levels = c("Non-carrier", "Carrier"))) %>%
    ggplot(aes(x = carrier, y = log2FC_depth, fill = carrier)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_violin(alpha = 0.6, colour = NA, scale = "width") +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.7) +
    geom_jitter(width = 0.1, height = 0, size = 0.5, alpha = 0.35, colour = "grey20") +
    scale_fill_manual(values = carrier_colours, guide = "none") +
    facet_wrap(~ gene_lab, nrow = 2) +
    labs(x = "", y = "Bin depth log2FC (high vs low salt)",
         title = "Depth response by gene carriage — top 10 genes (highest depth-log2FC shift)") +
    theme_Publication() +
    theme(strip.text = element_text(size = rel(0.65)))

ggsave(file.path(out_dir, "gene_depth_violin_top10.pdf"), p_violin_top10, width = 12, height = 6.5, device = cairo_pdf)
cat("Saved: gene_depth_violin_top10.pdf\n")

# ── Collapsed functional-class forest plot ──────────────────────────────────
class_presence <- depth_gene_presence %>%
    inner_join(gene_class_map, by = "gene") %>%
    group_by(bin_id, study, class, log2FC_depth) %>%
    summarise(present = any(present), .groups = "drop")

write.csv2(class_presence, file.path(out_dir, "gene_depth_class_collapsed.csv"), row.names = FALSE)
cat("Saved gene_depth_class_collapsed.csv\n")

lm_by_class <- run_depth_lm_forest(
    class_presence %>% rename(item = class), "_classes", " — functional classes",
    min_n = min_n_gene_relaxed, apply_bh = FALSE
)

# ── Validation: does own-assembly depth response agree with the external
#    meta-analysis species-abundance effect, for meta-analysis-matched taxa? ────
# Species-tier matches only: genus-tier assemblies aren't necessarily the same
# species as the meta-analysis target, so mixing them in would validate the
# wrong organism's depth response against that target's abundance effect.
# Illustrative only — few assemblies per taxon (see n_assemblies_matched).
target_depth_validation <- matched_bins %>%
    filter(match_level == "species") %>%
    select(bin_id, study, target_tax, pooled_log2FC) %>%
    inner_join(depth_wide_hq %>% select(bin_id, study, log2FC_depth), by = c("bin_id", "study")) %>%
    group_by(target_tax, pooled_log2FC) %>%
    summarise(n_assemblies_with_depth = n(),
              mean_log2FC_depth = mean(log2FC_depth),
              median_log2FC_depth = median(log2FC_depth), .groups = "drop")

write.csv2(target_depth_validation, file.path(out_dir, "metaanalysis_taxa_depth_validation.csv"), row.names = FALSE)
cat(sprintf("Saved metaanalysis_taxa_depth_validation.csv — %d/%d species-level-matched taxa had usable depth data\n",
            nrow(target_depth_validation), n_distinct(matched_bins$target_tax[matched_bins$match_level == "species"])))

p_validation <- target_depth_validation %>%
    ggplot(aes(x = pooled_log2FC, y = mean_log2FC_depth)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(aes(size = n_assemblies_with_depth), colour = "#08306B", alpha = 0.8) +
    geom_text_repel(aes(label = target_tax), size = 3, fontface = "italic",
                     segment.colour = "grey60", segment.size = 0.3,
                     min.segment.length = 0, box.padding = 0.5, point.padding = 0.3,
                     max.overlaps = Inf, seed = 1) +
    scale_x_continuous(expand = expansion(mult = 0.3)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    scale_size_continuous(name = "Assemblies\nwith depth data") +
    labs(x = "Meta-analysis pooled log2FC (species abundance)",
         y = "Mean assembly depth log2FC (own MAGs)",
         title = "Assembly depth response vs meta-analysis species effect") +
    theme_Publication()

ggsave(file.path(out_dir, "metaanalysis_taxa_depth_validation.pdf"), p_validation,
       width = 8, height = 6, device = cairo_pdf)
cat("Saved: metaanalysis_taxa_depth_validation.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
