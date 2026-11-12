# Confirmatory: within-genus gene carriage vs depth response to salt
# — SALT-3 + BEAM assembly set
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: do assemblies carrying an osmoadaptation gene gain depth on a
# high-salt diet relative to assemblies of the SAME genus that lack it? This is
# the confirmatory test that the genes confer a salt-resistant phenotype — a
# within-person abundance shift (3_saltgenes_persample.R) cannot separate
# selection on carriers from a taxon moving for unrelated reasons, whereas a
# carrier/non-carrier contrast inside one genus can.
#
# Design: one row per bin (bins are co-assembled per participant, so carriage
# is fixed across the two salt conditions and only depth differs) —
#   outcome   = log2FC_depth = log2(high + pseudo) - log2(low + pseudo)
#   predictor = present (does this bin carry the gene)
#   model     = lm(log2FC_depth ~ present + genus + study), restricted to
#               genera holding at least one carrier AND one non-carrier bin
#   SEs       = cluster-robust (CR1) by participant, t-tests on G-1 df
# FDR across the pre-specified gene family only.
#
# Why clustered SEs and not a participant random intercept: of the
# participant x genus cells in this data, the overwhelming majority hold
# exactly one bin (reported by Section 2 below), so carriage barely varies
# within a participant x genus cell. Genus and participant compete for the
# same contrast — adjusting for genus makes the comparison between
# participants, and a participant random intercept would absorb it. Genus is
# kept as the stratum because isolating gene content from phylogeny is the
# point of the test; participant clustering then handles the non-independence
# of the several bins each participant contributes.
#
# Gene family is pre-specified on carrier availability (>= min_informative
# genera), which is known before any depth model is fitted, so it is not
# outcome-dependent selection. Genes below that are reported descriptively.
#
# Section 1: Load & build the bin-level depth / carriage / taxonomy table
# Section 2: Design diagnostics — informative genera and cell occupancy
# Section 3: Confirmatory within-genus contrast, per gene
# Section 4: trk at system level (colocalized operon, better powered than trkA)

library(tidyverse)
library(ggthemes)
library(ggsci)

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

out_dir <- "results/2_trials/combined/depth_carrier_confirmatory"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_completeness     <- 50   # MIMAG medium quality, same as 4a/4b
max_contamination    <- 10
min_informative      <- 5    # genera with both a carrier and a non-carrier bin

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: LOAD & BUILD THE BIN-LEVEL TABLE
# ══════════════════════════════════════════════════════════════════════════════

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built annotate_gene_counts.tsv (v9).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
genes_excluded <- character(0)

read_gene_assembly <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
        filter(!gene %in% genes_excluded) %>%
        mutate(study = study_name, present = value > 0)
}

df_long <- bind_rows(read_gene_assembly("data/SALT/annotate_gene_counts.tsv", "SALT3"),
                     read_gene_assembly("data/BEAM/annotate_gene_counts.tsv", "BEAM"))

core_genes <- setdiff(unique(df_long$gene), c("galE", "murB"))

tax_ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")

read_taxonomy <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        transmute(bin_id = str_remove(user_genome, "\\.fa$"), study = study_name, classification) %>%
        separate(classification, into = tax_ranks, sep = ";", fill = "right", remove = TRUE) %>%
        mutate(across(all_of(tax_ranks), ~ na_if(str_remove(.x, "^[a-z]__"), "")))
}

taxonomy <- bind_rows(
    read_taxonomy("data/SALT/gtdbtk_dastool_bins.bac120.summary.tsv", "SALT3"),
    read_taxonomy("data/BEAM/gtdbtk_summary.tsv", "BEAM")
)

# ── Bin depth, harmonised salt condition (same mapping as 4b) ─────────────────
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
    mutate(participant_id = str_remove(sample_id, "_(HSD|LSD)$"),
           salt_condition = if_else(str_detect(sample_id, "HSD$"), "high", "low"))

beam_placebo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    pull(ID)

depth_beam <- read_bin_depth("data/BEAM/bin_summary.tsv", "BEAM") %>%
    mutate(participant_id = str_remove(sample_id, "_V[0-9]+$"),
           salt_condition = case_when(str_detect(sample_id, "V2$") ~ "low",
                                      str_detect(sample_id, "V4$") ~ "high",
                                      TRUE ~ NA_character_)) %>%
    filter(participant_id %in% beam_placebo, !is.na(salt_condition))

depth_long <- bind_rows(depth_salt, depth_beam)

# Per-bin pseudocount: half that bin's own smallest observed non-zero depth,
# same convention as 4b.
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

bin_completeness <- bind_rows(
    read_tsv("data/SALT/checkm2_quality_report.tsv", show_col_types = FALSE) %>%
        transmute(bin_id = Name, study = "SALT3", completeness = Completeness, contamination = Contamination),
    read_tsv("data/BEAM/checkm2_summary.tsv", show_col_types = FALSE) %>%
        transmute(bin_id = Name, study = "BEAM", completeness = Completeness, contamination = Contamination)
)

bins <- depth_wide %>%
    inner_join(bin_completeness, by = c("bin_id", "study")) %>%
    filter(!is.na(completeness), completeness >= min_completeness, contamination < max_contamination) %>%
    left_join(taxonomy %>% select(bin_id, study, genus, species), by = c("bin_id", "study")) %>%
    filter(!is.na(genus)) %>%
    select(bin_id, study, participant_id, genus, species, log2FC_depth)

cat(sprintf("Bins with paired low/high depth, MIMAG-quality and a genus call: %d\n", nrow(bins)))
cat(sprintf("  participants: %d  |  genera: %d  |  SALT3: %d  BEAM: %d\n",
            n_distinct(bins$participant_id), n_distinct(bins$genus),
            sum(bins$study == "SALT3"), sum(bins$study == "BEAM")))

bin_gene <- bins %>%
    inner_join(df_long %>% filter(gene %in% core_genes) %>% select(bin_id, study, gene, present),
               by = c("bin_id", "study"))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: DESIGN DIAGNOSTICS
# ══════════════════════════════════════════════════════════════════════════════

cell_occupancy <- bins %>% count(participant_id, genus, name = "bins_in_cell") %>% count(bins_in_cell)
cat("\nBins per participant x genus cell:\n")
print(as.data.frame(cell_occupancy))
cat(sprintf("Cells with a single bin: %d / %d (%.1f%%) — why participant enters as a cluster, not a random intercept\n",
            cell_occupancy$n[cell_occupancy$bins_in_cell == 1], sum(cell_occupancy$n),
            100 * cell_occupancy$n[cell_occupancy$bins_in_cell == 1] / sum(cell_occupancy$n)))

informative <- bin_gene %>%
    group_by(gene, genus) %>%
    summarise(n_carrier = sum(present), n_non = sum(!present), .groups = "drop") %>%
    group_by(gene) %>%
    summarise(genera_informative = sum(n_carrier > 0 & n_non > 0),
              bins_informative   = sum((n_carrier + n_non)[n_carrier > 0 & n_non > 0]),
              carrier_bins       = sum(n_carrier[n_carrier > 0 & n_non > 0]),
              prevalence_overall = sum(n_carrier) / sum(n_carrier + n_non),
              .groups = "drop") %>%
    arrange(desc(genera_informative))

write.csv2(informative, file.path(out_dir, "gene_informative_genera.csv"), row.names = FALSE)
cat("\nInformative genera per gene (both a carrier and a non-carrier bin):\n")
print(as.data.frame(informative), digits = 3)

gene_family <- informative %>% filter(genera_informative >= min_informative) %>% pull(gene)
cat(sprintf("\nPre-specified family (>=%d informative genera): %d genes — %s\n",
            min_informative, length(gene_family), paste(gene_family, collapse = ", ")))
cat(sprintf("Reported descriptively only (1-%d genera): %s\n", min_informative - 1,
            paste(setdiff(informative$gene[informative$genera_informative > 0], gene_family), collapse = ", ")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: CONFIRMATORY WITHIN-GENUS CONTRAST
# ══════════════════════════════════════════════════════════════════════════════

# CR1 cluster-robust covariance. sandwich is not in the project environment, so
# this is written out: V = (X'X)^-1 (sum_g Xg' ug ug' Xg) (X'X)^-1, scaled by
# G/(G-1) * (n-1)/(n-k). Aliased coefficients (a genus level fully absorbed by
# the filtering) are dropped before inverting.
cluster_robust_se <- function(fit, cluster) {
    b  <- coef(fit)
    ok <- !is.na(b)
    X  <- model.matrix(fit)[, ok, drop = FALSE]
    u  <- residuals(fit)
    n  <- nrow(X); k <- ncol(X)
    cl <- as.character(cluster)
    G  <- length(unique(cl))
    if (G < 3 || n <= k) return(NULL)
    XtX_inv <- tryCatch(solve(crossprod(X)), error = function(e) NULL)
    if (is.null(XtX_inv)) return(NULL)
    meat <- matrix(0, k, k)
    for (g in unique(cl)) {
        i  <- which(cl == g)
        sg <- crossprod(X[i, , drop = FALSE], u[i])
        meat <- meat + tcrossprod(sg)
    }
    cc <- (G / (G - 1)) * ((n - 1) / (n - k))
    V  <- XtX_inv %*% meat %*% XtX_inv * cc
    se <- sqrt(diag(V))
    names(se) <- colnames(X)
    list(se = se, G = G, n = n, k = k)
}

fit_withingenus <- function(d, label) {
    # keep only genera with both carrier and non-carrier bins present
    keep_genera <- d %>%
        group_by(genus) %>%
        summarise(both = any(present) & any(!present), .groups = "drop") %>%
        filter(both) %>%
        pull(genus)
    d <- d %>% filter(genus %in% keep_genera) %>% droplevels()
    if (nrow(d) < 10 || n_distinct(d$genus) < min_informative) return(NULL)

    # study enters only when both studies contribute bins here
    form <- if (n_distinct(d$study) > 1) {
        log2FC_depth ~ present + genus + study
    } else {
        log2FC_depth ~ present + genus
    }
    fit <- tryCatch(lm(form, data = d), error = function(e) NULL)
    if (is.null(fit) || is.na(coef(fit)["presentTRUE"])) return(NULL)

    cr <- cluster_robust_se(fit, d$participant_id)
    if (is.null(cr) || !"presentTRUE" %in% names(cr$se)) return(NULL)

    est <- unname(coef(fit)["presentTRUE"])
    se  <- unname(cr$se["presentTRUE"])
    df  <- cr$G - 1                      # cluster-robust t on G-1 df
    tst <- est / se

    tibble(
        item               = label,
        n_bins             = nrow(d),
        n_carrier          = sum(d$present),
        n_genera           = n_distinct(d$genus),
        n_participants     = cr$G,
        estimate           = round(est, 4),
        se                 = round(se, 4),
        ci_low             = round(est - qt(0.975, df) * se, 4),
        ci_high            = round(est + qt(0.975, df) * se, 4),
        df                 = df,
        pval               = round(2 * pt(-abs(tst), df), 5)
    )
}

res_genes <- bind_rows(lapply(gene_family, function(g)
    fit_withingenus(bin_gene %>% filter(gene == g), g)))

if (nrow(res_genes) == 0) {
    cat("\nNo gene produced an estimable within-genus model — nothing to report\n")
} else {
    res_genes <- res_genes %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        arrange(pval)

    write.csv2(res_genes, file.path(out_dir, "depth_carrier_withingenus_genes.csv"), row.names = FALSE)
    cat(sprintf("\nSaved depth_carrier_withingenus_genes.csv — %d genes modelled, %d p<0.05, %d q<0.05\n",
                nrow(res_genes), sum(res_genes$pval < 0.05), sum(res_genes$qval < 0.05)))
    print(as.data.frame(res_genes %>% select(item, n_bins, n_carrier, n_genera, n_participants,
                                             estimate, ci_low, ci_high, pval, qval)), digits = 3)

    p_forest <- res_genes %>%
        arrange(estimate) %>%
        mutate(item = factor(item, levels = item), sig = qval < 0.05) %>%
        ggplot(aes(x = estimate, y = item)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_segment(aes(x = ci_low, xend = ci_high, yend = item), colour = "grey40", linewidth = 0.5) +
        geom_point(aes(shape = sig), size = 2.5, colour = "black") +
        scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                           labels = c(`TRUE` = "q < 0.05", `FALSE` = "q >= 0.05"),
                           name = "FDR") +
        labs(x = "Depth log2FC, carrier vs non-carrier of the same genus", y = "",
             title = "Within-genus gene carriage vs depth response to salt",
             subtitle = "lm(log2FC_depth ~ present + genus + study), participant-clustered SEs") +
        theme_Publication()

    ggsave(file.path(out_dir, "depth_carrier_withingenus_genes.pdf"), p_forest,
           width = 8, height = max(3, 0.32 * nrow(res_genes) + 1.8))
    cat("Saved: depth_carrier_withingenus_genes.pdf\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: trk AT SYSTEM LEVEL
# ══════════════════════════════════════════════════════════════════════════════

# Colocalized system calls give trk more informative genera than trkA alone
# (trkA sits near 80% prevalence, so within many genera every bin carries it
# and the contrast vanishes). The other eight systems have too few complete
# carriers in these assemblies to contrast at all — see 5_saltgenes_systems.R.
read_systems <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        transmute(bin_id, study = study_name, system, present)
}

systems <- bind_rows(read_systems("data/SALT/merged_systems.tsv", "SALT3"),
                     read_systems("data/BEAM/merged_systems.tsv", "BEAM"))

bin_system <- bins %>% inner_join(systems, by = c("bin_id", "study"))

sys_informative <- bin_system %>%
    group_by(system, genus) %>%
    summarise(n_carrier = sum(present), n_non = sum(!present), .groups = "drop") %>%
    group_by(system) %>%
    summarise(genera_informative = sum(n_carrier > 0 & n_non > 0), .groups = "drop") %>%
    arrange(desc(genera_informative))
cat("\nInformative genera per system:\n")
print(as.data.frame(sys_informative))

sys_family <- sys_informative %>% filter(genera_informative >= min_informative) %>% pull(system)
res_systems <- bind_rows(lapply(sys_family, function(s)
    fit_withingenus(bin_system %>% filter(system == s), s)))

if (nrow(res_systems) == 0) {
    cat("No system produced an estimable within-genus model\n")
} else {
    res_systems <- res_systems %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        arrange(pval)
    write.csv2(res_systems, file.path(out_dir, "depth_carrier_withingenus_systems.csv"), row.names = FALSE)
    cat(sprintf("\nSaved depth_carrier_withingenus_systems.csv — %d system(s) modelled\n", nrow(res_systems)))
    print(as.data.frame(res_systems %>% select(item, n_bins, n_carrier, n_genera, n_participants,
                                               estimate, ci_low, ci_high, pval, qval)), digits = 3)
}
