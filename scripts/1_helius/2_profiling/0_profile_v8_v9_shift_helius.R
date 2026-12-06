# What refdb v9 did to the HELIUS profile matrix
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: for each family, how far did its per-sample abundance move between
# the v8 profile run (data/HELIUS/archive/profile_gene_counts_old.tsv) and the
# v9 run, and does its rank ordering across samples survive? Any result from
# this layer that predates the v9 run has to be judged against the answer: a
# family whose Spearman correlation between the two runs is high keeps its
# earlier associations, and one whose correlation is low does not.
#
# The v9 run differs in two ways at once. The reference database grew, and
# profile now applies a DIAMOND+HMM cascade that gives reads on precision-
# flagged families a second opinion (scripts/profile_detectors.R). Which of the
# two moved a family is readable from its detector class: a cascaded family
# with a large drop was carrying false reads under v8.
#
# Writes one table and one figure; changes nothing else in the pipeline.

library(tidyverse)
library(ggthemes)

source("scripts/profile_detectors.R")

out_dir <- "results/1_helius/2_profiling/profile_v8_v9_shift"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── The two matrices on one key ────────────────────────────────────────────────
new <- read_profile_counts("HELIUS") %>% rename(v9 = rpm)
old <- read_tsv("data/HELIUS/archive/profile_gene_counts_old.tsv",
                show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "sampleID", values_to = "v8")

paired <- inner_join(new, old, by = c("gene", "sampleID"))
cat(sprintf("Genes in both runs: %d | samples in both: %d | paired cells: %d\n",
            n_distinct(paired$gene), n_distinct(paired$sampleID), nrow(paired)))
cat(sprintf("In v9 only: %s\n",
            paste(setdiff(new$gene, old$gene), collapse = ", ")))
cat(sprintf("In v8 only: %s\n",
            paste(setdiff(old$gene, new$gene), collapse = ", ")))

# ── Per-family shift ──────────────────────────────────────────────────────────
# Spearman is the quantity that matters for the regressions: they fit on a
# log-transformed abundance, so a uniform rescaling between runs leaves every
# coefficient's significance intact and only re-ranking breaks a result.
shift <- paired %>%
    group_by(gene) %>%
    summarise(n = n(),
              median_v8 = median(v8, na.rm = TRUE),
              median_v9 = median(v9, na.rm = TRUE),
              fold = median_v9 / median_v8,
              prev_v8 = mean(v8 > 0, na.rm = TRUE),
              prev_v9 = mean(v9 > 0, na.rm = TRUE),
              rho = suppressWarnings(cor(v8, v9, method = "spearman",
                                         use = "complete.obs")),
              .groups = "drop") %>%
    annotate_profile_class(gene_col = "gene") %>%
    # Below the 10% detection threshold the downstream scripts apply, the
    # correlation rests on a handful of non-zero cells and says nothing: mrpB
    # is at 1.5% prevalence in both runs and its rho of 0.75 is noise, not a
    # reproducibility problem. Those families never reach a model anyway.
    mutate(verdict = case_when(
        is.na(rho)                      ~ "no overlap",
        prev_v8 < 0.10 & prev_v9 < 0.10 ~ "too sparse to judge",
        rho >= 0.95                     ~ "reproduces",
        rho >= 0.80                     ~ "shifted",
        TRUE                            ~ "does not reproduce")) %>%
    arrange(rho)

write.csv2(shift %>% select(gene, n, median_v8, median_v9, fold, prev_v8, prev_v9,
                            rho, verdict, detector_class, cascaded = cascade_burden,
                            precision, cross_share),
           file.path(out_dir, "profile_v8_v9_shift.csv"), row.names = FALSE)

cat("\n=== Per-family shift, v8 -> v9 (ascending Spearman) ===\n")
print(as.data.frame(shift %>% select(gene, median_v8, median_v9, fold,
                                     prev_v9, rho, verdict, detector_class)),
      row.names = FALSE, digits = 3)

cat("\n=== Verdict counts ===\n")
print(shift %>% count(verdict, detector_class))

void <- shift %>% filter(verdict == "does not reproduce") %>% pull(gene)
cat(sprintf("\nEarlier profiling results on these families do not carry over: %s\n",
            paste(void, collapse = ", ")))

# ── Figure ────────────────────────────────────────────────────────────────────
theme_Publication <- function(base_size = 13) {
    theme_foundation(base_size = base_size) +
        theme(panel.background = element_rect(colour = NA, fill = NA),
              plot.background  = element_rect(colour = NA, fill = NA),
              axis.line        = element_line(colour = "black"),
              panel.grid.major = element_line(colour = "#f0f0f0"),
              panel.grid.minor = element_blank(),
              axis.title       = element_text(face = "bold", size = rel(0.85)),
              plot.title       = element_text(face = "bold", size = rel(0.95)),
              legend.position  = "bottom")
}

p <- shift %>%
    filter(!is.na(rho)) %>%
    mutate(gene = fct_reorder(gene, rho)) %>%
    ggplot(aes(rho, gene, colour = detector_class)) +
    geom_segment(aes(x = 0, xend = rho, yend = gene), linewidth = 0.4) +
    geom_point(size = 2.4) +
    geom_vline(xintercept = c(0.8, 0.95), linetype = "dashed",
               colour = "grey45", linewidth = 0.3) +
    scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = c(clean = "#2E6DA8",
                                   cascade_dependent = "#C85A26",
                                   paralog_mixed = "#6A49A8",
                                   uncalibrated = "grey60")) +
    labs(x = "Spearman correlation, v8 vs v9 abundance",
         y = NULL, colour = NULL,
         title = "How far each family moved when profile went to refdb v9",
         subtitle = sprintf("%d samples shared by the two runs; dashed lines at 0.80 and 0.95",
                            n_distinct(paired$sampleID))) +
    theme_Publication()

ggsave(file.path(out_dir, "profile_v8_v9_shift.pdf"), p, width = 7.5, height = 7)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
