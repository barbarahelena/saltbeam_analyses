# Species-level differential depth, pooled SALT-3 + BEAM — assembly set
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The MetaPhlAn-based LinDA pipelines (scripts/2_trials/1_per_study/salt3/4a_linda_microbes.R,
# scripts/2_trials/1_per_study/beam/4a_linda_microbes_beam.R + their meta-analysis in
# scripts/2_trials/2_composition/1a_linda_metaanalysis.R) test species-level relative
# abundance across a full sample x species matrix. Assembly depth cannot be
# tested the same way: bin_summary.tsv only carries depth at the participant a
# bin was co-assembled from (every SALT-3 bin has exactly 2 non-missing depth
# values, every BEAM bin exactly 3 — see scripts/2_trials/4_annotation/4_saltgenes_assembly.R
# Section 6), so a species only gets a paired low/high-salt depth point from the
# participants who happened to assemble a MAG of that species. There is no
# per-sample compositional feature table for MicrobiomeStat::linda() to bias-
# correct, and per-study participant counts are small on their own — using
# SALT-3's complete taxonomy (data/SALT/gtdbtk_dastool_bins.bac120.summary.tsv,
# 740/769 bins classified; the older data/SALT/gtdbtk_summary.tsv only covered
# 111/769 and badly undercounted SALT-3 throughout this whole pipeline family),
# SALT-3 alone still has 0 species reaching a useful within-study n. Two
# independent per-study tests + a metafor meta-analysis (the usual pattern)
# would therefore make SALT-3 contribute nothing.
#
# Design used here instead:
#   - Pool SALT-3 (all participants, HSD/LSD) + BEAM (placebo only, V2/V4) bins
#     per species into ONE paired analysis, maximising participants per species
#     (93 species reach n>=3 pooled vs 0 for SALT-3 alone; 17 reach n>=6, the
#     minimum for 80%-power on even a large effect). `study` is not modelled as
#     a covariate: per-species df is already minimal, and not every species has
#     data from both studies.
#   - One-sample paired t-test on log2FC_depth per species (not Wilcoxon): exact
#     Wilcoxon signed-rank cannot reach p<0.05 two-sided until n>=6
#     (min two-sided p = 2*0.5^n), which would silently zero out every result
#     below that — a t-test at least remains a defined, interpretable test at
#     small n, at the cost of a normality assumption that few-observation data
#     can't really verify either way.
#   - An explicit power table (min detectable Cohen's d by n, via the
#     noncentral t-distribution) makes the "couple of subjects" caveat
#     quantitative rather than a vague warning.
#
# Section 1: Pooled paired species-depth table (SALT-3 + BEAM placebo)
# Section 2: Power context — minimum detectable effect size by n
# Section 3: Per-species one-sample paired t-test + BH correction
# Section 4: Plots (forest plot, paired dot plots for tested species)

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)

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

out_dir <- "results/2_trials/combined/linda_species_assembly"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: POOLED PAIRED SPECIES-DEPTH TABLE
# ══════════════════════════════════════════════════════════════════════════════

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

read_bin_depth <- function(path, study_name) {
    df <- read_tsv(path, show_col_types = FALSE)
    depth_cols <- grep("^Depth ", names(df), value = TRUE)
    df %>%
        transmute(bin_id = str_remove(bin, "\\.fa$"), across(all_of(depth_cols), as.numeric)) %>%
        pivot_longer(-bin_id, names_to = "sample_raw", values_to = "depth") %>%
        filter(!is.na(depth)) %>%
        transmute(bin_id, study = study_name, sample_id = str_remove(sample_raw, "^Depth "), depth)
}

# SALT-3: all participants, HSD (high) vs LSD (low)
depth_salt <- read_bin_depth("data/SALT/bin_summary.tsv", "SALT3") %>%
    mutate(
        participant_id = str_remove(sample_id, "_(HSD|LSD)$"),
        salt_condition  = if_else(str_detect(sample_id, "HSD$"), "high", "low")
    )

# BEAM: placebo group only, V2 (low) vs V4 (high) — same convention as
# scripts/2_trials/1_per_study/beam/4a_linda_microbes_beam.R and 4_saltgenes_assembly.R.
# Butyrate arm is excluded to avoid confounding the salt effect with the
# supplement; V5 (washout) has no low/high-salt equivalent and is dropped.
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

depth_long <- bind_rows(depth_salt, depth_beam)

# Per-bin pseudocount: half that bin's own smallest observed non-zero depth,
# rather than one constant shared across bins of very different typical depth.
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

# ── Bin completeness (CheckM2, both studies) ────────────────────────────────
# Same MIMAG medium-quality filter as 4_saltgenes_assembly.R Section 6 —
# unreliable low-quality bins would otherwise dominate an already tiny
# per-species n.
min_completeness  <- 50
max_contamination <- 10

completeness_salt <- read_tsv("data/SALT/checkm2_quality_report.tsv", show_col_types = FALSE) %>%
    transmute(bin_id = Name, study = "SALT3", completeness = Completeness, contamination = Contamination)
completeness_beam <- read_tsv("data/BEAM/checkm2_summary.tsv", show_col_types = FALSE) %>%
    transmute(bin_id = Name, study = "BEAM", completeness = Completeness, contamination = Contamination)
bin_completeness <- bind_rows(completeness_salt, completeness_beam)

depth_wide_hq <- depth_wide %>%
    left_join(bin_completeness, by = c("bin_id", "study")) %>%
    filter(!is.na(completeness), completeness >= min_completeness,
           !is.na(contamination), contamination < max_contamination)

cat(sprintf("Bins with paired low/high-salt depth, MIMAG medium-quality filter (>=%d%% complete, <%d%% contamination): %d / %d\n",
            min_completeness, max_contamination, nrow(depth_wide_hq), nrow(depth_wide)))

# ── Species classification ──────────────────────────────────────────────────
# Species-level GTDB-Tk calls only — unclassified bins have no stable feature
# identity to pool across participants (parallels dropping unclassified GGB
# bins in the MetaPhlAn species table, scripts/2_trials/1_per_study/salt3/4a_linda_microbes.R).
taxonomy <- bind_rows(tax_salt, tax_beam) %>% select(bin_id, study, genus, species)

species_pairs <- depth_wide_hq %>%
    left_join(taxonomy, by = c("bin_id", "study")) %>%
    filter(!is.na(species))

cat(sprintf("Species-classified, high-quality, paired bins pooled (SALT-3 + BEAM placebo): %d, spanning %d distinct species\n",
            nrow(species_pairs), n_distinct(species_pairs$species)))

write.csv2(species_pairs, file.path(out_dir, "species_depth_pooled_bins.csv"), row.names = FALSE)
cat("Saved species_depth_pooled_bins.csv — bin-level paired depths, all classified species (n>=1)\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: POWER CONTEXT — MINIMUM DETECTABLE EFFECT SIZE BY N
# ══════════════════════════════════════════════════════════════════════════════
# One-sample paired t-test power via the noncentral t-distribution (base R —
# the `pwr` package isn't installed in this environment, and the formula is
# short enough not to need it). Reported as Cohen's d because per-species
# depth scales vary too widely for an absolute log2FC threshold to mean the
# same thing across species.

t_power <- function(d, n, alpha = 0.05) {
    df   <- n - 1
    ncp  <- d * sqrt(n)
    tcrit <- qt(1 - alpha / 2, df)
    pt(tcrit, df, ncp = ncp, lower.tail = FALSE) + pt(-tcrit, df, ncp = ncp, lower.tail = TRUE)
}

min_detectable_d <- function(n, target_power, alpha = 0.05) {
    if (n < 2) return(NA_real_)
    f <- function(d) t_power(d, n, alpha) - target_power
    upper <- 10
    while (f(upper) < 0 && upper < 1000) upper <- upper * 2
    uniroot(f, c(1e-4, upper))$root
}

max_n_observed <- species_pairs %>% count(species) %>% pull(n) %>% max()
n_range <- 2:max(max_n_observed, 10)

power_table <- tibble(n = n_range) %>%
    mutate(
        min_d_80pct = map_dbl(n, min_detectable_d, target_power = 0.80),
        min_d_50pct = map_dbl(n, min_detectable_d, target_power = 0.50)
    )

write.csv2(power_table, file.path(out_dir, "power_by_n.csv"), row.names = FALSE)

# n needed for an 80%-powered large effect (Cohen's d = 1) — the headline
# number for "how many subjects would this analysis actually need".
n_for_d1_80pct <- power_table %>% filter(min_d_80pct <= 1) %>% slice_min(n, n = 1) %>% pull(n)
cat(sprintf("Saved power_by_n.csv — a one-sample paired t-test needs n>=%d participants to have 80%% power for a large effect (Cohen's d=1) at alpha=0.05\n",
            if (length(n_for_d1_80pct) == 0) NA else n_for_d1_80pct))

p_power <- power_table %>%
    pivot_longer(starts_with("min_d"), names_to = "target", values_to = "min_d") %>%
    mutate(target = recode(target, min_d_80pct = "80% power", min_d_50pct = "50% power")) %>%
    ggplot(aes(x = n, y = min_d, colour = target)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = c("80% power" = "#08306B", "50% power" = "#6BAED6"), name = "") +
    scale_x_continuous(breaks = n_range) +
    labs(x = "Participants per species (n)", y = "Minimum detectable effect (Cohen's d)",
         title = "Power context — one-sample paired t-test on species depth log2FC",
         caption = "Most testable species in this analysis have n = 3-6 participants: only large, highly consistent effects are detectable.") +
    theme_Publication()

ggsave(file.path(out_dir, "power_by_n.pdf"), p_power, width = 7, height = 5.5, device = cairo_pdf)
cat("Saved: power_by_n.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: PER-SPECIES ONE-SAMPLE PAIRED T-TEST
# ══════════════════════════════════════════════════════════════════════════════
# Floor of n>=3 (df>=2) — below that a t-test's own SD estimate is too
# unstable to report at all. Species below this floor are still in
# species_depth_pooled_bins.csv (Section 1) for descriptive use, just not
# tested here.
min_n_test <- 3

species_n <- species_pairs %>%
    group_by(species) %>%
    summarise(n_bins = n(), n_SALT3 = sum(study == "SALT3"), n_BEAM = sum(study == "BEAM"), .groups = "drop")

cat(sprintf("\nSpecies by pooled n: >=2: %d | >=3 (testable): %d | >=4: %d | >=6 (80%%-powered for d=1, see n_for_d1_80pct): %d\n",
            sum(species_n$n_bins >= 2), sum(species_n$n_bins >= min_n_test),
            sum(species_n$n_bins >= 4), sum(species_n$n_bins >= if (length(n_for_d1_80pct) == 0) Inf else n_for_d1_80pct)))

test_one_species <- function(df) {
    fit <- t.test(df$log2FC_depth, mu = 0)
    tibble(
        n_bins   = nrow(df),
        estimate = round(unname(fit$estimate), 4),
        lfcSE    = round(sd(df$log2FC_depth) / sqrt(nrow(df)), 4),
        ci_low   = round(fit$conf.int[1], 4),
        ci_high  = round(fit$conf.int[2], 4),
        stat     = round(unname(fit$statistic), 4),
        df_t     = unname(fit$parameter),
        pval     = fit$p.value
    )
}

species_results <- species_pairs %>%
    left_join(species_n %>% select(species, n_bins), by = "species") %>%
    filter(n_bins >= min_n_test) %>%
    group_by(species) %>%
    group_modify(~ test_one_species(.x)[, -1]) %>%   # n_bins already carried via left_join
    ungroup() %>%
    left_join(species_n, by = "species") %>%
    mutate(
        qval = p.adjust(pval, method = "BH"),
        pval = round(pval, 5), qval = round(qval, 5),
        sig  = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**", pval < 0.05 ~ "*", TRUE ~ ""),
        power_tier = if_else(n_bins >= (if (length(n_for_d1_80pct) == 0) Inf else n_for_d1_80pct),
                              "adequate for large effect (d=1)", "underpowered — exploratory only")
    ) %>%
    select(species, n_bins, n_SALT3, n_BEAM, log2FC = estimate, lfcSE, ci_low, ci_high,
           stat, df_t, pval, qval, sig, power_tier) %>%
    arrange(pval)

write.csv2(species_results, file.path(out_dir, "species_depth_results.csv"), row.names = FALSE)
cat(sprintf("Saved species_depth_results.csv — %d species tested (n>=%d), %d significant (p<0.05), %d (q<0.05)\n",
            nrow(species_results), min_n_test, sum(species_results$pval < 0.05), sum(species_results$qval < 0.05)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4: PLOTS
# ══════════════════════════════════════════════════════════════════════════════

# ── Forest plot — all tested species, ordered by effect size ──────────────────
# Point size encodes n (participants) so the reader sees statistical weight
# directly on the plot, not just in a caption.
p_forest <- species_results %>%
    arrange(log2FC) %>%
    mutate(species = factor(species, levels = species), sig_p = pval < 0.05) %>%
    ggplot(aes(x = log2FC, y = species)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_segment(aes(x = ci_low, xend = ci_high, yend = species), colour = "grey40", linewidth = 0.5) +
    geom_point(aes(shape = sig_p, size = n_bins), colour = "black") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < 0.05", `FALSE` = "p ≥ 0.05"),
                        name = "Significance") +
    scale_size_continuous(name = "Participants\n(n)", range = c(1.5, 5), breaks = scales::pretty_breaks(4)) +
    labs(x = "log2 fold change (low → high salt), pooled SALT-3 + BEAM assembly depth", y = "",
         title = "Species-level assembly depth response to salt condition",
         subtitle = sprintf("n = %d species tested (>=%d participants each)", nrow(species_results), min_n_test)) +
    theme_Publication() +
    theme(axis.text.y = element_text(face = "italic"))

ggsave(file.path(out_dir, "species_depth_forestplot.pdf"), p_forest,
       width = 8, height = max(4, 0.3 * nrow(species_results) + 2), device = cairo_pdf)
cat("Saved: species_depth_forestplot.pdf\n")

# ── Paired dot/line plots — species with p<0.05, one panel per species ────────
# Each point is one participant's bin; lines connect that participant's own
# low- and high-salt depth. Raw log2(depth) (not CLR) — this isn't a
# compositional comparison, it's each MAG's own paired depth ratio.
make_plot_species <- function(sp, df_sp, pval, qval, n_bins) {
    df_long <- df_sp %>%
        select(participant_id, study, depth_pseudo, low, high) %>%
        pivot_longer(c(low, high), names_to = "condition", values_to = "depth") %>%
        mutate(condition = factor(condition, levels = c("low", "high")),
               log2depth = log2(depth + depth_pseudo))

    ggplot(df_long, aes(x = condition, y = log2depth)) +
        geom_line(aes(group = participant_id), colour = "grey50", alpha = 0.6, linewidth = 0.4) +
        geom_point(aes(shape = study), colour = "grey20", size = 1.8, alpha = 0.85) +
        scale_shape_manual(values = c("SALT3" = 16, "BEAM" = 17), name = "Study") +
        scale_x_discrete(labels = c("low" = "Low salt", "high" = "High salt")) +
        labs(x = "", y = expression(log[2] * "(depth + pseudocount)"),
             title    = sp,
             subtitle = sprintf("n = %d  |  p = %.3f", n_bins, pval)) +
        theme_Publication() +
        theme(plot.title = element_text(face = "bold.italic", size = rel(0.75)))
}

sig_species <- species_results %>% filter(pval < 0.05) %>% arrange(pval)

if (nrow(sig_species) > 0) {
    plist <- lapply(seq_len(nrow(sig_species)), function(i) {
        r <- sig_species[i, ]
        make_plot_species(r$species, species_pairs %>% filter(species == r$species),
                           r$pval, r$qval, r$n_bins)
    })
    n  <- length(plist)
    nc <- min(3, n); nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)], nrow = nr, ncol = nc,
                    common.legend = TRUE, legend = "bottom")
    ggsave(pl, filename = file.path(out_dir, "species_depth_plots_significant.pdf"),
           width = nc * 3.5, height = nr * 3.8, limitsize = FALSE, device = cairo_pdf)
    cat(sprintf("Saved species_depth_plots_significant.pdf — %d species (p<0.05)\n", n))
} else {
    message("No species significant at p<0.05 — skipping species_depth_plots_significant.pdf (expected, given the power context above)")
}

message("\nDone. All outputs written to ", out_dir, "/")
