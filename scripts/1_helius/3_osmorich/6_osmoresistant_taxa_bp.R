# HELIUS — classify taxa as osmoresistant or osmosensitive, then test their abundance vs BP
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The two-step design: the osmoadaptation gene count SELECTS which taxa to test,
# and the regression exposure is their ABUNDANCE. (Scripts 4 and 5 instead used
# gene carriage itself as the exposure — a different question.)
#
#   step 1  score every classifiable taxon on the core panel (gene_panel.R) from
#           the carrier catalogue, and split into osmoresistant (top tercile) vs
#           osmosensitive (bottom tercile)
#   step 2  per taxon, y ~ log10(relative depth) + Age + Sex + n_bins
#
# Abundance is bin depth, not MetaPhlAn: the catalogue and the depth table share
# the GTDB namespace, so no taxon is lost to name matching and sp<digits>
# placeholders stay testable. Script 2 is the MetaPhlAn version of this same
# design and keeps only 13 osmoresistant genera after matching.
#
# The osmosensitive set is the control the design needs: if carrying the
# machinery matters, abundance should track BP in the resistant set and not in
# the sensitive one. That contrast is tested directly, as a group x abundance
# interaction, not read off two separate hit rates.
#
# Section 1: Score and classify taxa
# Section 2: Per-taxon abundance vs BP
# Section 3: Resistant vs sensitive — aggregate loads and the interaction

library(tidyverse)
library(ggthemes)
library(ggsci)


source("scripts/bin_quality.R")
source(file.path("scripts", "1_helius", "3_osmorich", "gene_panel.R"))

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
out_dir <- cohort_out("results/1_helius/3_osmorich/osmoresistant_taxa_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr     <- 0.10
# This script scores a taxon by how many CORE FAMILIES it carries, which is a
# different quantity from the mechanism count osmo_cuts() cuts in
# gene_panel.R: families, not distinct mechanisms, so the numbers are not
# comparable and the two sets of cuts are deliberately separate.
#
# These cuts were checked against the current panel rather than inherited: they
# leave 7 osmoresistant and 22 osmosensitive genera among the 32 testable, and
# 6 against 16 among species. Under the panel as it stood earlier today every
# testable taxon landed in osmoresistant and the control arm was empty, which
# is what stopped this script.
cut_resistant  <- 3   # carries >=3 core families
cut_sensitive  <- 1   # carries at most 1; score 2 is the excluded middle
covars       <- c("Age", "Sex")
tech_covar   <- "n_bins"
outcomes_lm  <- c("SBP", "DBP", "MAP")
outcomes_bin <- c("HT_BPMed")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SCORE AND CLASSIFY TAXA
# ══════════════════════════════════════════════════════════════════════════════

score_taxa <- function(file) {
    read.csv2(file.path(assembly_dir, file), stringsAsFactors = FALSE) %>%
        mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.)))) %>%
        filter(classifiable) %>%
        group_by(taxon) %>%
        summarise(osmo_score = sum(carrier & gene %in% core_genes(unique(.data$gene))),
                  n_bins_cat = first(n_bins), .groups = "drop")
}

n_core_panel <- length(core_genes(unique(
    read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
              stringsAsFactors = FALSE)$gene)))

genus_scores   <- score_taxa("saltgene_carriers_genus.csv")
species_scores <- score_taxa("saltgene_carriers_species.csv")
cat(sprintf("Scored taxa — genera: %d, species: %d (core panel)\n",
            nrow(genus_scores), nrow(species_scores)))

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>% mutate(mimag_hq = as.logical(mimag_hq))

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
    filter(!is.na(genus), genus != "", depth > 0, sampleID %in% clin$sampleID)

df <- clin %>% inner_join(bins %>% count(sampleID, name = "n_bins"), by = "sampleID")
cat(sprintf("Baseline participants: %d\n", nrow(df)))

# relative depth of each taxon within each sample
rel_at <- function(rank_col) {
    bins %>%
        filter(!is.na(.data[[rank_col]]), .data[[rank_col]] != "") %>%
        group_by(sampleID) %>% mutate(tot = sum(depth)) %>%
        group_by(sampleID, taxon = .data[[rank_col]], tot) %>%
        summarise(d = sum(depth), .groups = "drop") %>%
        mutate(rel = d / tot)
}

classify <- function(rank_col, scores, label) {
    rel <- rel_at(rank_col)
    nsamp <- n_distinct(rel$sampleID)
    prev <- rel %>% group_by(taxon) %>%
        summarise(prevalence = n() / nsamp, mean_rel = mean(rel), .groups = "drop")
    tested <- prev %>% filter(prevalence >= detect_thr) %>%
        inner_join(scores, by = "taxon")
    # Terciles collapse here: on the core panel most gut genera carry only 1-2
    # of the 18 families, so the 33rd and 67th centiles are the same value. The
    # split is therefore a fixed rule with a gap between the groups, and the
    # score distribution is printed so the thinness is visible.
    tested <- tested %>%
        mutate(group = case_when(osmo_score >= cut_resistant ~ "osmoresistant",
                                 osmo_score <= cut_sensitive ~ "osmosensitive",
                                 TRUE ~ "intermediate"),
               rank = label)
    cat(sprintf("\n%s: %d taxa at prevalence >=%.0f%% and scored | rule: sensitive <=%d, resistant >=%d\n",
                label, nrow(tested), 100 * detect_thr, cut_sensitive, cut_resistant))
    cat("  core osmo-score distribution: ")
    print(table(tested$osmo_score))
    print(as.data.frame(tested %>% count(group, name = "n_taxa")))
    list(rel = rel, tested = tested)
}

g <- classify("genus", genus_scores, "Genus")
s <- classify("species", species_scores, "Species")

taxa_tab <- bind_rows(g$tested, s$tested) %>% arrange(rank, desc(osmo_score))
write.csv2(taxa_tab, file.path(out_dir, "taxa_classified.csv"), row.names = FALSE)

cat("\nMost osmoresistant genera tested:\n")
print(as.data.frame(g$tested %>% filter(group == "osmoresistant") %>%
                        arrange(desc(osmo_score)) %>%
                        select(taxon, osmo_score, prevalence, mean_rel) %>% head(12)))
cat("\nMost osmosensitive genera tested:\n")
print(as.data.frame(g$tested %>% filter(group == "osmosensitive") %>%
                        arrange(osmo_score) %>%
                        select(taxon, osmo_score, prevalence, mean_rel) %>% head(8)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: PER-TAXON ABUNDANCE VS BP
# ══════════════════════════════════════════════════════════════════════════════

fit_ab <- function(rel, tx, outcome, binary, pseudo) {
    dat <- rel %>% filter(taxon == tx) %>%
        transmute(sampleID, log_rel = log10(rel + pseudo)) %>%
        right_join(df %>% select(sampleID, all_of(c(outcome, covars, tech_covar))),
                   by = "sampleID") %>%
        mutate(log_rel = replace_na(log_rel, log10(pseudo)))
    fm <- as.formula(paste(outcome, "~", paste(c("log_rel", covars, tech_covar),
                                               collapse = " + ")))
    mod <- try(if (binary) glm(fm, data = dat, family = binomial) else lm(fm, data = dat),
               silent = TRUE)
    if (inherits(mod, "try-error")) return(NULL)
    cf <- summary(mod)$coefficients
    if (!"log_rel" %in% rownames(cf)) return(NULL)
    tibble(taxon = tx, outcome = outcome, n = nobs(mod),
           estimate = cf["log_rel", 1], se = cf["log_rel", 2], pval = cf["log_rel", 4])
}

run_rank <- function(obj, label) {
    pseudo <- min(obj$rel$rel[obj$rel$rel > 0]) / 2
    tx <- obj$tested$taxon
    bind_rows(
        map_dfr(outcomes_lm,  function(o) map_dfr(tx, ~ fit_ab(obj$rel, .x, o, FALSE, pseudo))),
        map_dfr(outcomes_bin, function(o) map_dfr(tx, ~ fit_ab(obj$rel, .x, o, TRUE,  pseudo)))
    ) %>%
        left_join(obj$tested %>% select(taxon, osmo_score, group, prevalence, mean_rel),
                  by = "taxon") %>%
        group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup() %>%
        mutate(rank = label)
}

res <- bind_rows(run_rank(g, "Genus"), run_rank(s, "Species"))
write.csv2(res, file.path(out_dir, "taxon_abundance_bp_models.csv"), row.names = FALSE)

cat("\nFDR-significant taxon abundance vs BP (q < 0.05):\n")
print(as.data.frame(res %>% filter(qval < 0.05) %>%
                        select(rank, outcome, taxon, group, osmo_score, n,
                               estimate, se, pval, qval)))

cat("\nTop 3 per rank and outcome:\n")
print(as.data.frame(res %>% group_by(rank, outcome) %>% slice_min(pval, n = 3) %>% ungroup() %>%
                        select(rank, outcome, taxon, group, osmo_score, estimate, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: RESISTANT VS SENSITIVE
# ══════════════════════════════════════════════════════════════════════════════

# pooled abundance-BP slope within each group, and whether the two differ
pooled_by_group <- res %>%
    filter(group != "intermediate", is.finite(se), se > 0) %>%
    group_by(rank, outcome, group) %>%
    summarise(k = n(),
              pooled = sum(estimate / se^2) / sum(1 / se^2),
              se_pooled = sqrt(1 / sum(1 / se^2)),
              n_nominal = sum(pval < 0.05), .groups = "drop") %>%
    mutate(lo = pooled - 1.96 * se_pooled, hi = pooled + 1.96 * se_pooled,
           pval = 2 * pnorm(-abs(pooled / se_pooled)))

contrast <- pooled_by_group %>%
    select(rank, outcome, group, pooled, se_pooled) %>%
    pivot_wider(names_from = group, values_from = c(pooled, se_pooled)) %>%
    mutate(diff = pooled_osmoresistant - pooled_osmosensitive,
           se_diff = sqrt(se_pooled_osmoresistant^2 + se_pooled_osmosensitive^2),
           pval_diff = 2 * pnorm(-abs(diff / se_diff)))

write.csv2(pooled_by_group, file.path(out_dir, "pooled_by_group.csv"), row.names = FALSE)
write.csv2(contrast, file.path(out_dir, "resistant_vs_sensitive_contrast.csv"), row.names = FALSE)
cat("\nPooled abundance-BP slope by group:\n"); print(as.data.frame(pooled_by_group))
cat("\nResistant minus sensitive (the design's key contrast):\n")
print(as.data.frame(contrast %>% select(rank, outcome, pooled_osmoresistant,
                                        pooled_osmosensitive, diff, se_diff, pval_diff)))

# aggregate load: summed relative depth of each group, as one exposure
agg_load <- function(obj, label) {
    grp <- obj$tested %>% select(taxon, group) %>% filter(group != "intermediate")
    obj$rel %>% inner_join(grp, by = "taxon") %>%
        group_by(sampleID, group) %>% summarise(load = sum(rel), .groups = "drop") %>%
        pivot_wider(names_from = group, values_from = load, values_fill = 0) %>%
        mutate(rank = label)
}

agg <- bind_rows(agg_load(g, "Genus"), agg_load(s, "Species"))
agg_res <- map_dfr(c("Genus", "Species"), function(rk) {
    dat <- agg %>% filter(rank == rk) %>% inner_join(df, by = "sampleID")
    pseudo <- min(c(dat$osmoresistant, dat$osmosensitive)[c(dat$osmoresistant, dat$osmosensitive) > 0]) / 2
    dat <- dat %>% mutate(across(c(osmoresistant, osmosensitive), ~ log10(.x + pseudo)))
    map_dfr(c("osmoresistant", "osmosensitive"), function(e)
        map_dfr(c(outcomes_lm, outcomes_bin), function(o) {
            binary <- o %in% outcomes_bin
            fm <- as.formula(paste(o, "~", paste(c(e, covars, tech_covar), collapse = " + ")))
            m <- if (binary) glm(fm, dat, family = binomial) else lm(fm, dat)
            cf <- summary(m)$coefficients
            tibble(rank = rk, exposure = e, outcome = o, n = nobs(m),
                   estimate = cf[e, 1], se = cf[e, 2], pval = cf[e, 4])
        }))
}) %>% group_by(rank, outcome) %>% mutate(qval = p.adjust(pval, "BH")) %>% ungroup()

write.csv2(agg_res, file.path(out_dir, "aggregate_load_models.csv"), row.names = FALSE)
cat("\nAggregate load of each group vs BP:\n"); print(as.data.frame(agg_res))

p <- res %>%
    filter(group != "intermediate", outcome %in% outcomes_lm, rank == "Genus") %>%
    ggplot(aes(x = group, y = estimate, colour = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey45") +
    geom_jitter(aes(size = 1 / se), width = 0.15, alpha = 0.7) +
    facet_wrap(~ outcome, scales = "free_y") +
    scale_colour_manual(values = c("osmoresistant" = "#E64B35", "osmosensitive" = "#4DBBD5")) +
    scale_size_continuous(range = c(0.5, 3), guide = "none") +
    labs(x = NULL, y = "mmHg per log10 relative abundance", colour = NULL,
         title = "Abundance-BP slope, osmoresistant vs osmosensitive genera",
         subtitle = "Each point is one genus; the design predicts the red group sits away from zero and the blue group on it") +
    theme_Publication()
ggsave(file.path(out_dir, "resistant_vs_sensitive.pdf"), p, width = 11, height = 5)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: SPECIES, CONTINUOUS SCORE
# ══════════════════════════════════════════════════════════════════════════════

# Grouping into resistant/sensitive discards the 30 species scoring 2, which is
# over half the set. Here the score stays continuous and every species is used:
# each contributes its own abundance-BP slope, and the question is whether that
# slope rises with the score. Fitted inverse-variance weighted, so precisely
# estimated species count for more.
sp_res <- res %>% filter(rank == "Species", is.finite(se), se > 0)

cont_fit <- function(dat, o, drop_top = FALSE) {
    d <- dat %>% filter(outcome == o)
    if (drop_top) d <- d %>% filter(osmo_score < max(osmo_score))
    m <- lm(estimate ~ osmo_score, data = d, weights = 1 / se^2)
    cf <- coef(summary(m))["osmo_score", ]
    tibble(outcome = o, spec = if (drop_top) "excl. top scorer" else "all species",
           n_species = nrow(d), slope = cf[1], se = cf[2], pval = cf[4],
           lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
}

cont <- map_dfr(c(outcomes_lm, outcomes_bin), function(o)
    bind_rows(cont_fit(sp_res, o), cont_fit(sp_res, o, drop_top = TRUE)))
write.csv2(cont, file.path(out_dir, "species_continuous_score.csv"), row.names = FALSE)
cat("\nSpecies, continuous score — does the abundance-BP slope rise with the osmo score?\n")
print(as.data.frame(cont))

lab_dat <- sp_res %>%
    filter(outcome %in% outcomes_lm) %>%
    group_by(outcome) %>%
    filter(osmo_score >= 5 | pval < 0.05) %>%
    ungroup()

fit_lines <- cont %>% filter(spec == "all species", outcome %in% outcomes_lm)

p_cont <- sp_res %>%
    filter(outcome %in% outcomes_lm) %>%
    ggplot(aes(x = osmo_score, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se),
                  width = 0, colour = "grey75", linewidth = 0.3) +
    geom_point(aes(size = 1 / se, colour = mean_rel), alpha = 0.85) +
    geom_smooth(aes(weight = 1 / se^2), method = "lm", se = TRUE,
                colour = "#E64B35", fill = "#E64B35", alpha = 0.12, linewidth = 0.6) +
    ggrepel::geom_text_repel(data = lab_dat, aes(label = taxon), size = 2.3,
                             max.overlaps = 14, segment.colour = "grey70",
                             show.legend = FALSE) +
    geom_text(data = fit_lines, inherit.aes = FALSE,
              aes(x = Inf, y = Inf, label = sprintf("slope %+.3f  p = %.2f", slope, pval)),
              hjust = 1.05, vjust = 1.6, size = 2.7, colour = "#E64B35") +
    facet_wrap(~ outcome, scales = "free_y") +
    scale_colour_viridis_c(option = "mako", direction = -1, end = 0.85,
                           trans = "log10", name = "Mean relative abundance",
                           labels = scales::label_percent(accuracy = 0.1),
                           guide = guide_colourbar(barwidth = 10, barheight = 0.5,
                                                   title.position = "top",
                                                   title.hjust = 0.5)) +
    scale_size_continuous(range = c(0.8, 4), guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    labs(x = sprintf("Core osmoadaptation families carried (of %d)", n_core_panel),
         y = "mmHg per log10 relative abundance",
         title = "Each species' abundance-blood-pressure slope against its osmoadaptation score",
         subtitle = paste0(n_distinct(sp_res$taxon),
                           " species, depth abundance, adjusted for age, sex and bin count.\n",
                           "Point size = precision; red line = inverse-variance weighted fit. ",
                           "A rising line is what the hypothesis predicts.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "species_continuous_score.pdf"), p_cont, width = 13, height = 6)

cat("\nDone.\n")
