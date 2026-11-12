# HELIUS — a genome-size-adjusted osmoadaptation score for genera
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The raw core-gene count is confounded by genome size: it correlates with it at
# rho 0.52, and genome size plus completeness explain 25% of its variance
# (+1.16 families per Mb). The genera scoring zero are small-genome uncultured
# CAG-* taxa (median 1.24 Mb, 50% uncultured) against 2.32 Mb for the top
# scorers, so an unadjusted contrast is a genome-size contrast wearing an
# osmoadaptation label.
#
# This script scores genera on what they carry RELATIVE TO their genome size:
#   count   families carried in >=90% of the genus's bins (fixed in the genus,
#           rather than the >=50% "carrier" rule used elsewhere)
#   model   quasi-Poisson of that count on log10 genome size
#   score   Pearson residual — positive means enriched for its genome size
#   groups  top and bottom quintile of the residual, middle 60% excluded
#
# Section 1: High-confidence counts and genome size
# Section 2: Residual score and groups
# Section 3: Validation against known osmotolerant taxa
#
# Writes osmo_score_residual.csv, which scripts 7 and 8 read instead of
# computing a score of their own.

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

assembly_dir <- "results/1_helius/saltgenes_assembly_helius"
out_dir      <- "results/1_helius/osmo_score_residual"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_carriage_hi <- 0.9    # family must be in >=90% of the genus's bins
min_bins        <- 2
quintile        <- 0.2

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# Genera whose salt/osmotic tolerance is established independently of this data.
# Used only to check that the score tracks known biology — never to fit it.
known_tolerant <- c("Escherichia", "Klebsiella", "Enterobacter", "Citrobacter",
                    "Salmonella", "Shigella", "Hafnia", "Staphylococcus",
                    "Enterococcus", "Lactobacillus", "Ligilactobacillus",
                    "Limosilactobacillus", "Lactiplantibacillus", "Lacticaseibacillus",
                    "Bacillus", "Listeria", "Vibrio")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: HIGH-CONFIDENCE COUNTS AND GENOME SIZE
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))),
           carriage = as.numeric(str_replace(as.character(carriage), ",", ".")),
           n_bins   = as.numeric(n_bins))

panel <- report_panel(unique(carriers$gene))

counts <- carriers %>%
    filter(classifiable, gene %in% panel$core) %>%
    left_join(gene_class_map %>% select(gene, class), by = "gene") %>%
    group_by(genus = taxon) %>%
    summarise(n_bins        = first(n_bins),
              count_hi      = sum(carriage >= min_carriage_hi),
              classes_hi    = n_distinct(class[carriage >= min_carriage_hi]),
              count_loose   = sum(carrier),
              .groups = "drop") %>%
    filter(n_bins >= min_bins)

bin_ann <- read.csv2(file.path(assembly_dir, "bin_annotation_merged.csv"),
                     stringsAsFactors = FALSE) %>%
    mutate(mimag_hq = as.logical(mimag_hq),
           completeness = as.numeric(completeness),
           genome_size  = as.numeric(genome_size)) %>%
    filter_bin_quality() %>%
    filter(!is.na(genus), genus != "")

genome <- bin_ann %>%
    group_by(genus) %>%
    summarise(genome_Mb = median(genome_size) / 1e6,
              completeness = median(completeness), .groups = "drop")

dat <- counts %>% inner_join(genome, by = "genus")
cat(sprintf("Genera scored: %d (>=%d bins)\n", nrow(dat), min_bins))
cat(sprintf("Raw count vs genome size: rho = %.3f | vs completeness: rho = %.3f\n",
            cor(dat$count_hi, dat$genome_Mb, method = "spearman"),
            cor(dat$count_hi, dat$completeness, method = "spearman")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: RESIDUAL SCORE AND GROUPS
# ══════════════════════════════════════════════════════════════════════════════

fit <- glm(count_hi ~ log10(genome_Mb), data = dat, family = quasipoisson)
cat(sprintf("\nquasi-Poisson count ~ log10(genome size): beta = %+.2f, p = %.3g, dispersion = %.2f\n",
            coef(fit)[2], coef(summary(fit))[2, 4], summary(fit)$dispersion))

dat <- dat %>%
    mutate(expected   = fitted(fit),
           resid_score = residuals(fit, type = "pearson"))

cut_hi <- quantile(dat$resid_score, 1 - quintile)
cut_lo <- quantile(dat$resid_score, quintile)
dat <- dat %>%
    mutate(group = case_when(resid_score >= cut_hi ~ "osmoresistant",
                             resid_score <= cut_lo ~ "osmosensitive",
                             TRUE ~ "intermediate"),
           gen_norm = norm_genus(genus))

cat(sprintf("Residual cuts: sensitive <= %.2f, resistant >= %.2f\n", cut_lo, cut_hi))
print(as.data.frame(dat %>% count(group, name = "n_genera")))

cat("\nGenome size is no longer what separates the groups:\n")
print(as.data.frame(dat %>% group_by(group) %>%
    summarise(n = n(), median_genome_Mb = round(median(genome_Mb), 2),
              median_count_hi = median(count_hi),
              median_completeness = round(median(completeness), 1), .groups = "drop")))

kw <- kruskal.test(genome_Mb ~ factor(group), data = dat %>% filter(group != "intermediate"))
cat(sprintf("Genome size, resistant vs sensitive: Kruskal-Wallis p = %.3g\n", kw$p.value))
cat(sprintf("  (same test on the OLD count-based split: p = %.3g)\n",
            kruskal.test(genome_Mb ~ factor(ifelse(count_loose >= 3, "hi",
                                                   ifelse(count_loose <= 1, "lo", "mid"))),
                         data = dat %>% filter(count_loose >= 3 | count_loose <= 1))$p.value))

# collapse GTDB splits to the MetaPhlAn namespace, as scripts 7/8 need
out <- dat %>%
    group_by(gen_norm) %>%
    summarise(resid_score = max(resid_score),
              count_hi    = max(count_hi),
              classes_hi  = max(classes_hi),
              genome_Mb   = median(genome_Mb),
              gtdb_names  = paste(sort(genus), collapse = "/"),
              .groups = "drop") %>%
    mutate(group = case_when(resid_score >= cut_hi ~ "osmoresistant",
                             resid_score <= cut_lo ~ "osmosensitive",
                             TRUE ~ "intermediate"))
write.csv2(out, file.path(out_dir, "osmo_score_residual.csv"), row.names = FALSE)
cat(sprintf("\nWrote %d normalised genera for scripts 7/8\n", nrow(out)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: VALIDATION AGAINST KNOWN OSMOTOLERANT TAXA
# ══════════════════════════════════════════════════════════════════════════════

dat <- dat %>% mutate(known = str_remove(genus, "_[A-Z]+$") %in% known_tolerant)
cat(sprintf("\nKnown osmotolerant genera present in the catalogue: %d (%s)\n",
            sum(dat$known), paste(sort(dat$genus[dat$known]), collapse = ", ")))

if (sum(dat$known) >= 3) {
    val <- tibble(
        score = c("raw count (loose)", "high-confidence count", "genome-size residual"),
        auc = c(
            with(dat, mean(outer(count_loose[known], count_loose[!known], ">") +
                               0.5 * outer(count_loose[known], count_loose[!known], "=="))),
            with(dat, mean(outer(count_hi[known], count_hi[!known], ">") +
                               0.5 * outer(count_hi[known], count_hi[!known], "=="))),
            with(dat, mean(outer(resid_score[known], resid_score[!known], ">") +
                               0.5 * outer(resid_score[known], resid_score[!known], "==")))),
        p_wilcox = c(
            wilcox.test(count_loose ~ known, data = dat)$p.value,
            wilcox.test(count_hi ~ known, data = dat)$p.value,
            wilcox.test(resid_score ~ known, data = dat)$p.value))
    write.csv2(val, file.path(out_dir, "score_validation.csv"), row.names = FALSE)
    cat("\nDoes the score rank known osmotolerant genera above the rest?\n")
    cat("  (AUC = P(known ranks higher); 0.5 = no better than chance)\n")
    print(as.data.frame(val))
    cat("\nWhere the known-tolerant genera land:\n")
    print(as.data.frame(dat %>% filter(known) %>% arrange(desc(resid_score)) %>%
                            select(genus, genome_Mb, count_hi, resid_score, group)))
}

p_fit <- ggplot(dat, aes(x = genome_Mb, y = count_hi)) +
    geom_line(aes(y = expected), colour = "grey35", linewidth = 0.6) +
    geom_jitter(aes(colour = group, size = n_bins), width = 0, height = 0.12, alpha = 0.75) +
    ggrepel::geom_text_repel(data = dat %>% filter(known | abs(resid_score) > 3),
                             aes(label = genus), size = 2.4, max.overlaps = 18,
                             segment.colour = "grey70", show.legend = FALSE) +
    scale_colour_manual(values = c(osmoresistant = "#E64B35", osmosensitive = "#4DBBD5",
                                   intermediate = "grey70"), name = NULL) +
    scale_size_continuous(range = c(0.6, 3.5), trans = "log10", name = "HQ bins") +
    labs(x = "Median genome size (Mb)",
         y = sprintf("Core families carried in >=%.0f%% of bins", 100 * min_carriage_hi),
         title = "Osmoadaptation gene carriage against genome size",
         subtitle = paste0("Grey line = expected count for a genome of that size. ",
                           "Groups are the top and bottom quintile of the\nresidual, ",
                           "so they are enriched or depleted FOR their genome size, ",
                           "not merely large or small.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "score_vs_genome_size.pdf"), p_fit, width = 10, height = 7)

p_cmp <- dat %>%
    select(genus, group, `raw count` = count_loose, `residual score` = resid_score) %>%
    pivot_longer(c(`raw count`, `residual score`)) %>%
    ggplot(aes(x = value, fill = group)) +
    geom_histogram(bins = 30, colour = "white", linewidth = 0.2) +
    facet_wrap(~ name, scales = "free") +
    scale_fill_manual(values = c(osmoresistant = "#E64B35", osmosensitive = "#4DBBD5",
                                 intermediate = "grey70"), name = NULL) +
    labs(x = NULL, y = "Genera",
         title = "The residual score spreads genera that the raw count piles up",
         subtitle = "Raw count is discrete and compressed; the residual is continuous with real tails") +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "score_distributions.pdf"), p_cmp, width = 11, height = 4.5)

cat("\nDone.\n")
