# Baseline abundance of meta-analysis-significant species vs. BP effect of
# the high-low salt diet, per study
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: among the species with pval < 0.05 in the PRIMARY two-stage
# meta-analysis (scripts/3_saltbeam/1a_linda_metaanalysis.R), does baseline
# abundance correlate with the within-participant BP change on the high-salt
# vs. low-salt diet — assessed separately per study (facets), and on the two
# studies pooled together?
#
# Design: one row per participant (wide format)
#   outcome    = delta_BP  = BP_high − BP_low
#   predictor  = log10(species at low-salt baseline + pseudocount), the
#                pseudocount being half that species' own smallest observed
#                non-zero abundance
#   statistic  = Spearman correlation (x, delta_BP), computed independently
#                within SALT-3, within BEAM, and on both combined ("Pooled",
#                no covariate adjustment in any case)
#
# SALT-3 Healthy: low = LSD, high = HSD
# BEAM Placebo:   low = V2,  high = V4
#
# BP outcomes: office SBP, DBP, MAP; 24h ABPM SBP, DBP, MAP; PWV (SALT-3 only)
# FDR (BH) is applied within each BP outcome x study (incl. Pooled) combination,
# across the meta-analysis-significant species tested.

library(tidyverse)
library(ggthemes)
library(ggpubr)
library(ggsci)
library(ComplexHeatmap)
library(circlize)

# log10(relative abundance + pseudocount), per species independently. The
# pseudocount itself is per-species too: half that species' own smallest
# observed non-zero abundance, rather than one constant shared across
# species of very different typical abundance.
log_transform_wide <- function(wide_df, id_col) {
    species_cols <- setdiff(names(wide_df), id_col)
    species_mat  <- as.matrix(wide_df[, species_cols])
    log_pseudo <- apply(species_mat, 2, function(x) {
        nz <- x[x > 0]
        if (length(nz)) min(nz) / 2 else NA_real_
    })
    log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
    log_mat <- log10(sweep(species_mat, 2, log_pseudo, "+"))
    bind_cols(wide_df[id_col], as_tibble(log_mat))
}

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

fmt_p <- Vectorize(function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
})

dir.create("results/microbiome/bp_microbiome_metasig", recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — SPECIES SIGNIFICANT IN THE META-ANALYSIS (PRIMARY, pval < 0.05)
# ══════════════════════════════════════════════════════════════════════════════

meta_res <- read_csv2("results/microbiome/combined/linda_metaanalysis.csv",
                       show_col_types = FALSE)

meta_sig <- meta_res %>% filter(pval < 0.05)
species_sig <- meta_sig$species
tax_lookup  <- setNames(meta_sig$Tax, meta_sig$species)

cat(sprintf("Meta-analysis-significant species (PRIMARY, p<0.05): %d\n", length(species_sig)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — SALT-3 HEALTHY
# ══════════════════════════════════════════════════════════════════════════════

demo_salt <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit == "LSD", !is.na(sample_id), diagnosis_group == "Healthy") %>%
    select(participant_id, Age, sex)

# Compute delta BP: HSD − LSD, one row per participant
bp_salt_wide <- readRDS("data/processed_data/SALT3_long_bp.rds") %>%
    filter(visit %in% c("LSD", "HSD")) %>%
    select(participant_id, visit,
           sys_bp   = mean_sys_bp,
           dia_bp   = mean_dia_bp,
           MAP,
           abpm_sys = mean_24h_sys_ABPM,
           abpm_dia = mean_24h_dia_ABPM,
           PWV) %>%
    mutate(abpm_map = (abpm_sys + 2 * abpm_dia) / 3) %>%
    pivot_wider(names_from = visit,
                values_from = c(sys_bp, dia_bp, MAP, abpm_sys, abpm_dia, abpm_map, PWV)) %>%
    transmute(
        participant_id,
        delta_sys_bp   = sys_bp_HSD   - sys_bp_LSD,
        delta_dia_bp   = dia_bp_HSD   - dia_bp_LSD,
        delta_MAP      = MAP_HSD      - MAP_LSD,
        delta_abpm_sys = abpm_sys_HSD - abpm_sys_LSD,
        delta_abpm_dia = abpm_dia_HSD - abpm_dia_LSD,
        delta_abpm_map = abpm_map_HSD - abpm_map_LSD,
        delta_PWV      = PWV_HSD      - PWV_LSD
    )

# Baseline microbiome (LSD)
mp_salt_raw <- read_tsv("data/processed_data/metaphlan_salt.txt",
                        show_col_types = FALSE)

mp_salt_raw_abund <- mp_salt_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    filter(grepl("_LSD$", sample_id)) %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0) %>%
    mutate(participant_id = str_remove(sample_id, "_LSD$") %>%
               str_replace("^S", "SALT3_")) %>%
    select(-sample_id)

mp_salt <- log_transform_wide(mp_salt_raw_abund, "participant_id")

salt_wide <- bp_salt_wide %>%
    inner_join(demo_salt, by = "participant_id") %>%
    inner_join(mp_salt,   by = "participant_id") %>%
    mutate(study = "SALT-3")

cat(sprintf("SALT-3 Healthy — %d participants\n", nrow(salt_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — BEAM PLACEBO
# ══════════════════════════════════════════════════════════════════════════════

demo_beam <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Age, sex = Sex)

# Office BP: delta = V4 − V2
bp_office_beam <- readRDS("data/BEAM/officebp_summary.RDS") %>%
    filter(visit %in% c("V2", "V4")) %>%
    rename(participant_id = ID) %>%
    mutate(MAP = (Systolic + 2 * Diastolic) / 3) %>%
    select(participant_id, visit, sys_bp = Systolic, dia_bp = Diastolic, MAP) %>%
    pivot_wider(names_from = visit, values_from = c(sys_bp, dia_bp, MAP)) %>%
    transmute(
        participant_id,
        delta_sys_bp = sys_bp_V4 - sys_bp_V2,
        delta_dia_bp = dia_bp_V4 - dia_bp_V2,
        delta_MAP    = MAP_V4    - MAP_V2
    )

# ABPM: delta = V4 − V2
bp_abpm_beam <- readRDS("data/BEAM/abpm_total.RDS") %>%
    filter(visit %in% c("V2", "V4")) %>%
    rename(participant_id = ID) %>%
    select(participant_id, visit,
           abpm_sys = Total_systolic_Mean,
           abpm_dia = Total_diastolic_Mean,
           abpm_map = Total_MAP_Mean) %>%
    pivot_wider(names_from = visit, values_from = c(abpm_sys, abpm_dia, abpm_map)) %>%
    transmute(
        participant_id,
        delta_abpm_sys = abpm_sys_V4 - abpm_sys_V2,
        delta_abpm_dia = abpm_dia_V4 - abpm_dia_V2,
        delta_abpm_map = abpm_map_V4 - abpm_map_V2
    )

bp_beam_wide <- bp_office_beam %>%
    left_join(bp_abpm_beam, by = "participant_id") %>%
    mutate(delta_PWV = NA_real_)

# Baseline microbiome (V2)
mp_beam_raw <- read_tsv("data/processed_data/metaphlan_beam.txt",
                        show_col_types = FALSE)

mp_beam_raw_abund <- mp_beam_raw %>%
    filter(grepl("\\|s__[^|]+$", clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
    filter(grepl("_V2$", sample_id)) %>%
    pivot_wider(names_from = Tax, values_from = Abundance, values_fill = 0) %>%
    mutate(participant_id = str_remove(sample_id, "_V2$")) %>%
    select(-sample_id)

mp_beam <- log_transform_wide(mp_beam_raw_abund, "participant_id")

beam_wide <- bp_beam_wide %>%
    inner_join(demo_beam, by = "participant_id") %>%
    inner_join(mp_beam,   by = "participant_id") %>%
    mutate(study = "BEAM")

cat(sprintf("BEAM Placebo   — %d participants\n", nrow(beam_wide)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4 — COMBINE, RESTRICT TO META-ANALYSIS-SIGNIFICANT SPECIES
# ══════════════════════════════════════════════════════════════════════════════

delta_cols <- c("delta_sys_bp", "delta_dia_bp", "delta_MAP",
                "delta_abpm_sys", "delta_abpm_dia", "delta_abpm_map", "delta_PWV")
meta_cols  <- c("participant_id", "study", "Age", "sex")

species_avail <- intersect(species_sig, intersect(names(mp_salt), names(mp_beam)))
missing <- setdiff(species_sig, species_avail)
if (length(missing) > 0) {
    message(sprintf("  %d meta-significant species missing from baseline tables (dropped): %s",
                    length(missing), paste(missing, collapse = ", ")))
}
cat(sprintf("Meta-significant species with baseline abundance in both studies: %d / %d\n",
            length(species_avail), length(species_sig)))

df_log <- bind_rows(
    salt_wide %>% select(all_of(c(meta_cols, delta_cols, species_avail))),
    beam_wide %>% select(all_of(c(meta_cols, delta_cols, species_avail)))
) %>%
    mutate(study = factor(study, levels = c("SALT-3", "BEAM")))

cat(sprintf("Combined — %d participants total\n", nrow(df_log)))

# Add a "Pooled" stratum — same participants, both studies combined and
# treated as one group — alongside the per-study rows, so the correlation
# loop below produces per-study AND pooled results in one pass.
df_log <- bind_rows(df_log, df_log %>% mutate(study = "Pooled")) %>%
    mutate(study = factor(study, levels = c("SALT-3", "BEAM", "Pooled")))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5 — SPEARMAN CORRELATIONS, PER STUDY AND POOLED
# ══════════════════════════════════════════════════════════════════════════════
# x = log10 baseline abundance, y = delta BP; correlated independently within
# each study and, separately, on the pooled SALT-3 + BEAM sample (no
# covariate adjustment in any case).

bp_outcomes <- list(
    delta_sys_bp   = "ΔSBP (office, mmHg)",
    delta_dia_bp   = "ΔDBP (office, mmHg)",
    delta_MAP      = "ΔMAP (office, mmHg)",
    delta_abpm_sys = "Δ24h SBP (ABPM, mmHg)",
    delta_abpm_dia = "Δ24h DBP (ABPM, mmHg)",
    delta_abpm_map = "Δ24h MAP (ABPM, mmHg)",
    delta_PWV      = "ΔPWV (m/s)"
)

min_n <- 10
all_results <- list()

for (bp_var in names(bp_outcomes)) {
    cat(sprintf("\nRunning Spearman correlations — %s...\n", bp_var))
    cor_list <- list()

    for (sp in species_avail) {
        for (st in levels(df_log$study)) {
            sub <- df_log %>%
                filter(study == st) %>%
                transmute(x = .data[[sp]], y = .data[[bp_var]]) %>%
                filter(!is.na(x), !is.na(y))

            if (nrow(sub) < min_n) next

            ct <- tryCatch(
                suppressWarnings(cor.test(sub$x, sub$y, method = "spearman")),
                error = function(e) NULL
            )
            if (is.null(ct)) next

            cor_list[[length(cor_list) + 1]] <- tibble(
                species    = sp,
                Tax        = tax_lookup[[sp]],
                bp_outcome = bp_var,
                study      = st,
                n          = nrow(sub),
                rho        = round(unname(ct$estimate), 4),
                pval       = round(ct$p.value, 5)
            )
        }
    }

    if (length(cor_list) == 0) {
        cat("  No correlations computed — skipping\n")
        next
    }

    res <- bind_rows(cor_list) %>%
        group_by(study) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        arrange(study, pval)

    all_results[[bp_var]] <- res
    write.csv2(res,
               sprintf("results/microbiome/bp_microbiome_metasig/spearman_%s.csv", bp_var),
               row.names = FALSE)
    cat(sprintf("  Saved spearman_%s.csv — %d tests, %d significant (p<0.05)\n",
                bp_var, nrow(res), sum(res$pval < 0.05, na.rm = TRUE)))
}

res_combined <- bind_rows(all_results)
write.csv2(res_combined, "results/microbiome/bp_microbiome_metasig/spearman_all_outcomes.csv",
           row.names = FALSE)
cat(sprintf("\nSaved spearman_all_outcomes.csv — %d rows total\n", nrow(res_combined)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6 — FACETED SCATTER PLOTS (one page per species x BP outcome)
# ══════════════════════════════════════════════════════════════════════════════
# x = log10(baseline species), y = delta BP, facetted by study; each facet
# annotated with its own Spearman rho / p / q.

make_scatter_facet <- function(df, sp, taxname, bp_var, bp_label, stats_df) {
    d <- df %>%
        transmute(study, x = .data[[sp]], y = .data[[bp_var]]) %>%
        filter(!is.na(x), !is.na(y))

    labels <- stats_df %>%
        filter(species == sp, bp_outcome == bp_var) %>%
        mutate(label = sprintf("rho = %.2f\np = %s", rho, fmt_p(pval)))

    ggplot(d, aes(x = x, y = y)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_smooth(method = "lm", se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.8, alpha = 0.8) +
        geom_text(data = labels, aes(label = label), x = -Inf, y = Inf,
                  hjust = -0.08, vjust = 1.15, size = 2.8, inherit.aes = FALSE) +
        facet_wrap(~ study, scales = "free") +
        labs(
            title    = taxname,
            subtitle = bp_label,
            x        = "log10 abundance (baseline)",
            y        = bp_label
        ) +
        theme_Publication()
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(2, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist, labels = LETTERS[seq_len(n)],
                    nrow = nr, ncol = nc)
    ggsave(pl, filename = filename,
           width = nc * 7, height = nr * 3.5, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

for (bp_var in names(all_results)) {
    res      <- all_results[[bp_var]]
    bp_label <- bp_outcomes[[bp_var]]

    sp_order <- meta_sig %>% filter(species %in% species_avail) %>% pull(species)

    plist <- lapply(sp_order, function(sp)
        make_scatter_facet(df_log, sp, tax_lookup[[sp]], bp_var, bp_label, res))

    cat(sprintf("\n%s — %d species plotted\n", bp_var, length(plist)))

    if (length(plist) > 0) {
        arrange_and_save(
            plist,
            sprintf("results/microbiome/bp_microbiome_metasig/scatter_%s.pdf", bp_var)
        )
    }
}

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7 — HEATMAPS, PER STUDY (ComplexHeatmap)
# ══════════════════════════════════════════════════════════════════════════════
# rows = meta-analysis-significant species (ordered by meta-analysis pval),
# columns = BP outcome, fill = Spearman rho within the study, "*" = pval < 0.05
# (nominal, not FDR-corrected — this is a screening view over a small set of
# species already pre-filtered on the meta-analysis).

sp_order_ht <- meta_sig %>% filter(species %in% species_avail) %>% pull(species)
col_fun     <- colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B"))

build_bp_heatmap <- function(res_study, outcomes, filename, title, width) {
    outcomes_ht <- outcomes[outcomes %in% unique(res_study$bp_outcome)]

    rho_mat <- res_study %>%
        select(species, bp_outcome, rho) %>%
        pivot_wider(names_from = bp_outcome, values_from = rho) %>%
        column_to_rownames("species") %>%
        as.matrix()
    rho_mat <- rho_mat[sp_order_ht, outcomes_ht, drop = FALSE]

    pval_mat <- res_study %>%
        select(species, bp_outcome, pval) %>%
        pivot_wider(names_from = bp_outcome, values_from = pval) %>%
        column_to_rownames("species") %>%
        as.matrix()
    pval_mat <- pval_mat[sp_order_ht, outcomes_ht, drop = FALSE]

    rownames(rho_mat) <- tax_lookup[rownames(rho_mat)]
    colnames(rho_mat) <- unlist(bp_outcomes[colnames(rho_mat)])

    ht <- Heatmap(
        rho_mat,
        name              = "Spearman\nrho",
        col               = col_fun,
        na_col            = "grey90",
        cluster_rows      = FALSE,
        cluster_columns   = FALSE,
        row_names_side    = "left",
        row_names_gp      = gpar(fontface = "italic", fontsize = 9),
        column_names_gp   = gpar(fontsize = 9),
        column_names_rot  = 45,
        rect_gp           = gpar(col = "white", lwd = 1),
        cell_fun = function(j, i, x, y, width, height, fill) {
            p <- pval_mat[i, j]
            if (!is.na(p) && p < 0.05) {
                grid.text("*", x, y, gp = gpar(fontsize = 14, fontface = "bold"))
            }
        },
        column_title = title,
        heatmap_legend_param = list(at = c(-1, -0.5, 0, 0.5, 1))
    )

    cairo_pdf(sprintf("results/microbiome/bp_microbiome_metasig/%s.pdf", filename),
              width = width, height = 6.5)
    draw(ht, padding = unit(c(10, 10, 10, 10), "mm"))
    dev.off()
    cat(sprintf("\nSaved %s.pdf\n", filename))
}

heatmap_outcomes <- c("delta_sys_bp", "delta_dia_bp", "delta_MAP",
                      "delta_abpm_sys", "delta_abpm_dia", "delta_abpm_map")
office_outcomes <- c("delta_sys_bp", "delta_dia_bp", "delta_MAP")

res_salt3 <- res_combined %>% filter(study == "SALT-3")
build_bp_heatmap(res_salt3, heatmap_outcomes, "heatmap_salt3_spearman",
                 "Baseline abundance vs. ΔBP (SALT-3)", width = 12)
build_bp_heatmap(res_salt3, office_outcomes, "heatmap_salt3_spearman_office",
                 "Baseline abundance vs. Δoffice BP (SALT-3)", width = 6.5)

res_beam <- res_combined %>% filter(study == "BEAM")
build_bp_heatmap(res_beam, heatmap_outcomes, "heatmap_beam_spearman",
                 "Baseline abundance vs. ΔBP (BEAM)", width = 12)
build_bp_heatmap(res_beam, office_outcomes, "heatmap_beam_spearman_office",
                 "Baseline abundance vs. Δoffice BP (BEAM)", width = 6.5)

res_pooled <- res_combined %>% filter(study == "Pooled")
build_bp_heatmap(res_pooled, heatmap_outcomes, "heatmap_pooled_spearman",
                 "Baseline abundance vs. ΔBP (Pooled)", width = 12)
build_bp_heatmap(res_pooled, office_outcomes, "heatmap_pooled_spearman_office",
                 "Baseline abundance vs. Δoffice BP (Pooled)", width = 6.5)

message("\nDone. Results written to results/microbiome/bp_microbiome_metasig/")
