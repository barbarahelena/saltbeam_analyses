# What refdb v11 did to the profile matrices — HELIUS, SALT-3, BEAM
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: for each family, how far did its per-sample abundance move between
# the v9 profile run (data/<cohort>/archive/profile_rpm.tsv) and the v11 run,
# and does its rank ordering across samples survive? A profiling result from
# the v9 run carries over for a family whose Spearman correlation between the
# runs is high and does not for one whose correlation is low.
#
# The v11 run differs in three ways at once: a gene-catalog lookup settles
# most reads before translated search, the release reports only the units
# that pass its level test (scripts/profile_detectors.R), and RPM is per
# million of at most 10M processed reads, which puts v11 about 4x above v9.
# The last is a uniform rescaling within a sample; the log-scale models and
# Spearman ignore it, so the fold column is not a change in abundance.
#
# Families in the v9 matrix that v11 does not report are listed separately:
# their earlier results have no v11 counterpart at all.
#
# Writes one table and one figure; changes nothing else in the pipeline.

library(tidyverse)
library(ggthemes)

source("scripts/profile_detectors.R")

out_dir <- "results/profile_v9_v11_shift"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── The two matrices on one key, per cohort ───────────────────────────────────
read_v9 <- function(cohort) {
    m <- read_tsv(sprintf("data/%s/archive/profile_rpm.tsv", cohort),
                  show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "sampleID", values_to = "v9")
    if (cohort == "HELIUS") {
        m <- m %>%
            rename(fastq = sampleID) %>%
            inner_join(profile_sample_crosswalk(), by = "fastq") %>%
            select(gene, sampleID, v9)
    }
    m
}

cohorts <- c("HELIUS", "SALT", "BEAM")
paired <- map_dfr(cohorts, function(cohort) {
    new <- read_profile_counts(cohort) %>% rename(v11 = rpm)
    old <- read_v9(cohort)
    p <- inner_join(new, old, by = c("gene", "sampleID"))
    cat(sprintf("%s: genes in both runs %d | samples in both %d of %d (v11) | paired cells %d\n",
                cohort, n_distinct(p$gene), n_distinct(p$sampleID),
                n_distinct(new$sampleID), nrow(p)))
    cat(sprintf("  in v9 only (no v11 count): %s\n",
                paste(sort(setdiff(old$gene, new$gene)), collapse = ", ")))
    cat(sprintf("  in v11 only: %s\n",
                paste(sort(setdiff(new$gene, old$gene)), collapse = ", ")))
    p %>% mutate(cohort = cohort)
})

# ── Per-family shift ──────────────────────────────────────────────────────────
shift <- paired %>%
    group_by(cohort, gene) %>%
    summarise(n = n(),
              median_v9 = median(v9, na.rm = TRUE),
              median_v11 = median(v11, na.rm = TRUE),
              fold = median_v11 / median_v9,
              prev_v9 = mean(v9 > 0, na.rm = TRUE),
              prev_v11 = mean(v11 > 0, na.rm = TRUE),
              rho = suppressWarnings(cor(v9, v11, method = "spearman",
                                         use = "complete.obs")),
              .groups = "drop") %>%
    annotate_profile_class(gene_col = "gene") %>%
    # Below the 10% detection threshold the downstream scripts apply, the
    # correlation rests on a handful of non-zero cells and says nothing.
    mutate(verdict = case_when(
        is.na(rho)                        ~ "no overlap",
        prev_v9 < 0.10 & prev_v11 < 0.10  ~ "too sparse to judge",
        rho >= 0.95                       ~ "reproduces",
        rho >= 0.80                       ~ "shifted",
        TRUE                              ~ "does not reproduce"),
        in_panel = gene %in% profile_gene_gate(unique(gene))) %>%
    arrange(cohort, rho)

write.csv2(shift %>% select(cohort, gene, n, median_v9, median_v11, fold,
                            prev_v9, prev_v11, rho, verdict, in_panel,
                            detector_class, precision, recall, cross_share),
           file.path(out_dir, "profile_v9_v11_shift.csv"), row.names = FALSE)

cat("\n=== Per-family shift, v9 -> v11 (ascending Spearman) ===\n")
print(as.data.frame(shift %>% select(cohort, gene, median_v9, median_v11, fold,
                                     prev_v11, rho, verdict, in_panel)),
      row.names = FALSE, digits = 3)

cat("\n=== Verdict counts ===\n")
print(shift %>% count(cohort, verdict) %>% pivot_wider(names_from = cohort, values_from = n,
                                                       values_fill = 0))

for (c in cohorts) {
    void <- shift %>% filter(cohort == c, verdict == "does not reproduce") %>% pull(gene)
    cat(sprintf("%s: v9 results on these families do not carry over: %s\n",
                c, if (length(void)) paste(void, collapse = ", ") else "none"))
}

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

gene_order <- shift %>% filter(cohort == "HELIUS") %>% arrange(rho) %>% pull(gene)
p <- shift %>%
    filter(!is.na(rho)) %>%
    mutate(gene = factor(gene, levels = unique(c(gene_order, gene))),
           cohort = factor(cohort, levels = cohorts)) %>%
    ggplot(aes(rho, gene, colour = detector_class, shape = in_panel)) +
    geom_segment(aes(x = 0, xend = rho, yend = gene), linewidth = 0.4) +
    geom_point(size = 2.2) +
    geom_vline(xintercept = c(0.8, 0.95), linetype = "dashed",
               colour = "grey45", linewidth = 0.3) +
    facet_wrap(~cohort, nrow = 1) +
    scale_x_continuous(limits = c(min(0, min(shift$rho, na.rm = TRUE)), 1),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = c(clean = "#2E6DA8",
                                   cascade_dependent = "#C85A26",
                                   paralog_mixed = "#6A49A8",
                                   uncalibrated = "grey60")) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       labels = c(`TRUE` = "in panel", `FALSE` = "omnipresent, dropped")) +
    labs(x = "Spearman correlation, v9 vs v11 abundance",
         y = NULL, colour = NULL, shape = NULL,
         title = "How far each family moved when profile went to refdb v11",
         subtitle = "Samples shared by the two runs; dashed lines at 0.80 and 0.95") +
    theme_Publication()

ggsave(file.path(out_dir, "profile_v9_v11_shift.pdf"), p, width = 11, height = 6.5)

cat(sprintf("\nDone. Written to %s/\n", out_dir))
