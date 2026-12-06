# HELIUS — does a given osmoadaptation gene act differently in different taxa?
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Scripts 2-4 summed the gene panel into a per-strain count, which assumes the
# 23 families are interchangeable. They are not — betA makes glycine betaine
# from choline, kdpA imports potassium, nhaA exports sodium, otsA/otsB make
# trehalose. This script drops the count and tests one gene in one taxon at a
# time.
#
# Unit: a (gene, taxon) pair. Among participants carrying the taxon, strains
# differ in whether they carry that gene, so the exposure is that binary
# contrast with the taxon held fixed.
#   stage 1  y ~ carries_gene + Age + Sex + n_bins
#   stage 2  per gene, pool its taxon-specific effects and test Cochran's Q
#
# Stage 2 is the point: heterogeneity IS the question. A gene whose effect is
# the same everywhere gives I^2 near zero; a gene that acts differently
# depending on who carries it gives high I^2 and a small p_het.
#
# Taxon depth is deliberately NOT adjusted out — if carrying the gene helps a
# strain persist, depth is a mediator (see script 4, section 5).
# Thresholds: >=40 carriers of the taxon, >=10 of them with and >=10 without
# the gene. Run at genus and species rank; narrow genes (betA, otsA, mrp*) clear
# this in at most one taxon, which is itself part of the answer.
#
# Section 1: Per-bin gene presence joined to depth and taxonomy
# Section 2: Stage 1 — one model per (gene, taxon)
# Section 3: Stage 2 — heterogeneity of each gene across taxa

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

assembly_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
# Cohort switch (SALTBEAM_HELIUS_COHORT); sourced here because out_dir is set
# before this script's other shared files are loaded.
source("scripts/helius_cohort.R")

out_dir <- cohort_out("results/1_helius/3_osmorich/osmogene_by_taxon_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Empty: galE, murB and mazG are panel genes under the galE/murB/mazG
# osmoadaptation report, not housekeeping controls. Controls are quantities
# now — see scripts/genome_size_controls.R.
housekeeping_genes <- character(0)

# Class map as in 6_saltgenes_class_helius_heatmap_ethnicity.R, restricted to
# the families these runs emit. `core` marks the classes that are specifically
# osmoadaptation: compatible solutes and ion handling. Glutathione and General
# stress are redox and generic stress responses that happen to be induced by
# osmotic shock, so a hit in those is not evidence about salt.
gene_class_map <- tribble(
    ~gene,              ~class,                        ~core,
    "betA",             "Glycine betaine synthesis",   TRUE,
    "opuAA",            "Glycine betaine transport",   TRUE,
    "opuAB",            "Glycine betaine transport",   TRUE,
    "betL",             "Glycine betaine transport",   TRUE,
    "proX",             "Glycine betaine transport",   TRUE,
    "otsA",             "Trehalose",                   TRUE,
    "otsB",             "Trehalose",                   TRUE,
    "otsA_otsB_fused",  "Trehalose",                   TRUE,
    "ectA",             "Ectoine",                     TRUE,
    "ectC",             "Ectoine",                     TRUE,
    "trkA",             "Potassium transport",         TRUE,
    "ktrA",             "Potassium transport",         TRUE,
    "kdpA",             "Potassium transport",         TRUE,
    "mrpA_mrpB_fused",  "Na+/H+ antiport",             TRUE,
    "mrpB",             "Na+/H+ antiport",             TRUE,
    "mrpE",             "Na+/H+ antiport",             TRUE,
    "mrpF",             "Na+/H+ antiport",             TRUE,
    "mrpG",             "Na+/H+ antiport",             TRUE,
    "nhaA",             "Na+/H+ antiport",             TRUE,
    "gshA",             "Glutathione",                 FALSE,
    "gshB",             "Glutathione",                 FALSE,
    "gor",              "Glutathione",                 FALSE,
    "cspA",             "General stress",              FALSE,
    "mazG",             "General stress",              FALSE,
    "galE",             "General stress",              FALSE
)
min_carriers       <- 40
min_each_side      <- 10
covars             <- c("Age", "Sex")
tech_covar         <- "n_bins"
outcomes_lm        <- c("SBP", "DBP", "MAP")
outcomes_bin       <- c("HT_BPMed")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: PER-BIN GENE PRESENCE JOINED TO DEPTH AND TAXONOMY
# ══════════════════════════════════════════════════════════════════════════════

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq))

# Detector quality: scripts/detector_classes.R, which pins the annotate-scale
# benchmark to the refdb version that built annotate_gene_counts.tsv (v9).
# No family is dropped — the old F1 gate read
# the PER-READ benchmark, the wrong scale for annotate, and cut 19 of 43 families
# asymmetrically across mechanism classes. Callers that make a directional claim
# should use genes_unusable_for("presence"|"absence") explicitly.
source("scripts/detector_classes.R")
source("scripts/bin_quality.R")
genes_excluded <- character(0)

gene_long <- read_tsv("data/HELIUS/annotate_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "bin_id", values_to = "value") %>%
    filter(!gene %in% genes_excluded) %>%
    mutate(present = value > 0)

depth <- map_dfr(1:3, function(b)
    suppressWarnings(read_tsv(sprintf("data/HELIUS/bin_depths_summary_%d.tsv", b),
                              show_col_types = FALSE)) %>%
        pivot_longer(-bin, names_to = "sampleID", values_to = "depth") %>%
        filter(!is.na(depth))) %>%
    mutate(bin_id = str_remove(bin, "[.]fa$")) %>%
    filter(!str_detect(bin, "Unbinned"))

clin <- helius_clinical() %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

bins <- depth %>%
    inner_join(bin_ann, by = "bin_id") %>%
    filter_bin_quality() %>%
    filter(!is.na(genus), genus != "", depth > 0,
           sampleID %in% clin$sampleID)

n_bins_tab <- bins %>% count(sampleID, name = "n_bins")
df <- clin %>% inner_join(n_bins_tab, by = "sampleID")
cat(sprintf("Baseline participants: %d | HQ bin x sample rows: %d\n", nrow(df), nrow(bins)))

bin_gene <- bins %>%
    select(bin_id, sampleID, genus, species) %>%
    inner_join(gene_long %>% filter(!gene %in% housekeeping_genes), by = "bin_id")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: STAGE 1 — ONE MODEL PER (GENE, TAXON)
# ══════════════════════════════════════════════════════════════════════════════

# carries_gene is per participant: does any of their bins of this taxon have it
carriage_at <- function(rank_col) {
    bin_gene %>%
        filter(!is.na(.data[[rank_col]]), .data[[rank_col]] != "") %>%
        group_by(gene, taxon = .data[[rank_col]], sampleID) %>%
        summarise(carries_gene = as.integer(any(present)), .groups = "drop")
}

eligible_at <- function(carr) {
    carr %>%
        group_by(gene, taxon) %>%
        summarise(n_carriers = n(), n_pos = sum(carries_gene),
                  n_neg = sum(1 - carries_gene), .groups = "drop") %>%
        filter(n_carriers >= min_carriers, n_pos >= min_each_side, n_neg >= min_each_side)
}

fit_cell <- function(carr, gn, tx, outcome, binary) {
    dat <- carr %>% filter(gene == gn, taxon == tx) %>%
        inner_join(df %>% select(sampleID, all_of(c(outcome, covars, tech_covar))),
                   by = "sampleID")
    if (n_distinct(dat$carries_gene) < 2) return(NULL)
    fm <- as.formula(paste(outcome, "~", paste(c("carries_gene", covars, tech_covar),
                                               collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!"carries_gene" %in% rownames(cf)) return(NULL)
    tibble(gene = gn, taxon = tx, outcome = outcome, n = nobs(mod),
           estimate = cf["carries_gene", 1], se = cf["carries_gene", 2],
           pval = cf["carries_gene", 4])
}

run_rank <- function(rank_col, label) {
    carr <- carriage_at(rank_col)
    elig <- eligible_at(carr)
    cat(sprintf("\n%s: testable (gene x taxon) cells = %d | genes = %d | taxa = %d\n",
                label, nrow(elig), n_distinct(elig$gene), n_distinct(elig$taxon)))
    if (nrow(elig) == 0) return(NULL)
    res <- bind_rows(
        map_dfr(outcomes_lm, function(o)
            pmap_dfr(elig %>% select(gene, taxon), ~ fit_cell(carr, .x, .y, o, FALSE))),
        map_dfr(outcomes_bin, function(o)
            pmap_dfr(elig %>% select(gene, taxon), ~ fit_cell(carr, .x, .y, o, TRUE)))
    ) %>%
        left_join(elig, by = c("gene", "taxon")) %>%
        group_by(outcome) %>%
        mutate(qval = p.adjust(pval, method = "BH")) %>%
        ungroup() %>%
        mutate(rank = label)
    res
}

stage1 <- bind_rows(run_rank("genus", "Genus"), run_rank("species", "Species")) %>%
    left_join(gene_class_map, by = "gene")
write.csv2(stage1, file.path(out_dir, "gene_by_taxon_bp_models.csv"), row.names = FALSE)

cat(sprintf("\nTestable cells by panel: core osmoadaptation %d, non-core (redox/general) %d\n",
            sum(stage1$core & stage1$outcome == "SBP"),
            sum(!stage1$core & stage1$outcome == "SBP")))

cat("\nFDR-significant (gene x taxon) cells (q < 0.05):\n")
print(as.data.frame(stage1 %>% filter(qval < 0.05) %>%
                        select(rank, outcome, gene, class, core, taxon, n_pos, n_neg,
                               estimate, se, pval, qval)))

cat("\nStrongest cell per gene (SBP, genus rank):\n")
print(as.data.frame(stage1 %>% filter(rank == "Genus", outcome == "SBP") %>%
                        group_by(gene) %>% slice_min(pval, n = 1) %>% ungroup() %>%
                        select(gene, taxon, n, estimate, se, pval, qval) %>%
                        arrange(pval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: STAGE 2 — HETEROGENEITY OF EACH GENE ACROSS TAXA
# ══════════════════════════════════════════════════════════════════════════════

# For each gene with >=3 taxa: pool its taxon-specific effects and test whether
# they are consistent. High I^2 / small p_het = the gene's effect depends on who
# carries it, which is the hypothesis under test.
stage2 <- stage1 %>%
    filter(is.finite(se), se > 0) %>%
    group_by(rank, outcome, gene, class, core) %>%
    filter(n() >= 3) %>%
    summarise(k = n(),
              pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)),
              Q = sum((estimate - sum(estimate / se^2) / sum(1 / se^2))^2 / se^2),
              spread = max(estimate) - min(estimate),
              .groups = "drop") %>%
    mutate(pval_pooled = 2 * pnorm(-abs(pooled / se_pooled)),
           I2 = pmax(0, 100 * (Q - (k - 1)) / Q),
           p_het = pchisq(Q, df = k - 1, lower.tail = FALSE)) %>%
    group_by(rank, outcome) %>%
    mutate(q_het = p.adjust(p_het, method = "BH")) %>%
    ungroup() %>%
    arrange(rank, outcome, p_het)

write.csv2(stage2, file.path(out_dir, "gene_heterogeneity_across_taxa.csv"), row.names = FALSE)

cat("\nPer-gene heterogeneity across taxa (genus rank) — does the effect depend on the carrier?\n")
print(as.data.frame(stage2 %>% filter(rank == "Genus") %>%
                        select(outcome, gene, class, core, k, pooled, pval_pooled,
                               I2, p_het, q_het)))

cat("\nGenes with nominally heterogeneous effects (p_het < 0.05):\n")
print(as.data.frame(stage2 %>% filter(p_het < 0.05) %>%
                        select(rank, outcome, gene, class, core, k, I2, p_het, q_het, spread)))

# Is taxon-specificity a property of the core osmoadaptation genes, or only of
# the redox/general-stress ones that a tighter panel would drop?
by_core <- stage2 %>%
    group_by(rank, core) %>%
    summarise(n_gene_outcome = n(), median_I2 = median(I2),
              n_het_nominal = sum(p_het < 0.05), n_het_fdr = sum(q_het < 0.05),
              .groups = "drop")
write.csv2(by_core, file.path(out_dir, "heterogeneity_by_panel.csv"), row.names = FALSE)
cat("\nHeterogeneity by panel (core = compatible solutes + ion handling):\n")
print(as.data.frame(by_core))

plot_genes <- stage2 %>% filter(rank == "Genus", outcome == "SBP", k >= 5) %>% pull(gene)

if (length(plot_genes) > 0) {
    pd <- stage1 %>%
        filter(rank == "Genus", outcome == "SBP", gene %in% plot_genes,
               is.finite(se), se > 0) %>%
        mutate(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
               lab = fct_reorder(paste0(taxon, "__", gene), estimate))
    pooled_lines <- stage2 %>% filter(rank == "Genus", outcome == "SBP", gene %in% plot_genes)

    p <- ggplot(pd, aes(x = estimate, y = lab)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
        geom_vline(data = pooled_lines, aes(xintercept = pooled),
                   colour = "#E64B35", linewidth = 0.5) +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0,
                       colour = "grey65", linewidth = 0.3) +
        geom_point(aes(size = 1 / se), colour = "grey20", alpha = 0.85) +
        geom_text(data = pooled_lines, inherit.aes = FALSE,
                  aes(x = Inf, y = -Inf,
                      label = sprintf("I2 = %.0f%%  p_het = %.2f", I2, p_het)),
                  hjust = 1.05, vjust = -0.8, size = 2.5, colour = "#E64B35") +
        facet_wrap(~ gene, scales = "free_y", ncol = 3) +
        scale_y_discrete(labels = function(x) str_remove(x, "__.*$")) +
        scale_size_continuous(range = c(0.5, 2.5), guide = "none") +
        labs(x = "SBP difference (mmHg) if the strain carries the gene", y = NULL,
             title = "One osmoadaptation gene at a time, in each genus that carries it",
             subtitle = paste0("Among carriers of each genus; red line = that gene's pooled effect. ",
                               "I2 near zero means the gene behaves the same\nin every genus — ",
                               "the hypothesis of taxon-specific effects predicts the opposite.")) +
        theme_Publication() +
        theme(axis.text.y = element_text(size = rel(0.5)),
              plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
    ggsave(file.path(out_dir, "gene_by_genus_sbp.pdf"), p, width = 13, height = 9)
}

cat("\nDone.\n")
