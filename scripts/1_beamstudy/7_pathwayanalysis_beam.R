# Linear mixed models for HUMAnN metabolic pathways — BEAM study (placebo group)
# Barbara Verhaar, bjh.verhaar@gmail.com
# Pathway CPM data: V2 (baseline) → V4 (4 weeks) → V5 (1 week washout)
# Placebo group only. LMM reference = V2; contrasts: visitV4, visitV5

library(tidyverse)
library(ggthemes)
library(ggsci)
library(ggpubr)
library(lme4)
library(lmerTest)

# ── Theme ──────────────────────────────────────────────────────────────────────
theme_Publication <- function(base_size = 14, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(0.8), hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.65)),
            text             = element_text(),
            panel.background = element_rect(colour = NA),
            plot.background  = element_rect(colour = NA),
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

visit_colors <- c("V2" = "#1F77B4FF", "V4" = "#FF7F0EFF", "V5" = "#2CA02CFF")
visit_labels <- c("V2" = "Baseline", "V4" = "Treatment\n(4w)", "V5" = "Washout\n(1w)")

# ── Demographics ───────────────────────────────────────────────────────────────
demo_wide <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Sex, Age, eGFR, Treatment_group)

placebo_ids <- demo_wide$participant_id
cat(sprintf("Placebo participants: %d\n", length(placebo_ids)))

# ── HUMAnN pathway table ───────────────────────────────────────────────────────
# Keep only pathway-level (unstratified) rows.
# Stratified rows contain "|" (e.g. "PWY|g__Genus.s__Species").
# Drop UNMAPPED and UNINTEGRATED.
pw_raw <- read_tsv("data/processed_data/humann_beam.txt", show_col_types = FALSE)

pw_clean <- pw_raw %>%
    filter(!grepl("\\|", Pathway),
           !Pathway %in% c("UNMAPPED", "UNINTEGRATED"))

cat(sprintf("Pathways after removing stratified rows: %d\n", nrow(pw_clean)))

# Build lookup: pathway_id → human-readable description
pathway_lookup <- tibble(
    pathway_id  = sub(":.*", "", pw_clean$Pathway) %>% trimws(),
    description = sub("^[^:]+:\\s*", "", pw_clean$Pathway) %>% trimws()
)

# Pivot to samples × pathways (pathway ID as column name)
pw_long <- pw_clean %>%
    mutate(pathway_id = sub(":.*", "", Pathway) %>% trimws()) %>%
    select(-Pathway) %>%
    pivot_longer(-pathway_id, names_to = "sample_id", values_to = "cpm") %>%
    pivot_wider(names_from = pathway_id, values_from = cpm, values_fill = 0)

# Parse sample IDs and filter to placebo + focus visits
pw_joined <- pw_long %>%
    mutate(
        participant_id = str_remove(sample_id, "_V[0-9]+$"),
        visit          = str_extract(sample_id, "V[0-9]+$")
    ) %>%
    filter(participant_id %in% placebo_ids,
           visit %in% c("V2", "V4", "V5")) %>%
    left_join(demo_wide, by = "participant_id") %>%
    mutate(visit = factor(visit, levels = c("V2", "V4", "V5")))

df_all <- pw_joined
pathway_cols <- pathway_lookup$pathway_id

cat(sprintf("\nParticipants with ≥1 pathway sample (placebo): %d\n",
            n_distinct(df_all$participant_id)))
cat("Samples per visit:\n")
print(table(df_all$visit))

# ── Prevalence filter ──────────────────────────────────────────────────────────
# CPM data: threshold of 25 CPM, detected in ≥30% of samples per visit.
# OR logic across visits catches pathways that appear or disappear over time.
abund_thr <- 10
prev_thr  <- 0.50

prev_in_visit <- function(df_sub, pw) {
    sum(df_sub[[pw]] > abund_thr, na.rm = TRUE) / nrow(df_sub) >= prev_thr
}

v2_all <- df_all %>% filter(visit == "V2")
v4_all <- df_all %>% filter(visit == "V4")
v5_all <- df_all %>% filter(visit == "V5")

pass_all <- vapply(pathway_cols,
                   function(pw) prev_in_visit(v2_all, pw) |
                                prev_in_visit(v4_all, pw) |
                                prev_in_visit(v5_all, pw),
                   logical(1))
pathways_keep <- pathway_cols[pass_all]
cat(sprintf("\nPathways after prevalence filter (OR across visits): %d / %d\n",
            length(pathways_keep), length(pathway_cols)))

# ── Log-transform ──────────────────────────────────────────────────────────────
# log2(CPM + pseudocount), per pathway: half that pathway's own smallest
# observed non-zero CPM value, rather than one constant (e.g. 1) shared
# across pathways of very different typical abundance.
pathway_pseudo <- vapply(pathways_keep, function(pw) {
    nz <- df_all[[pw]][df_all[[pw]] > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
}, numeric(1))
pathway_pseudo[is.na(pathway_pseudo)] <- min(pathway_pseudo, na.rm = TRUE)

df_log <- df_all %>%
    mutate(across(all_of(pathways_keep), ~ log2(. + pathway_pseudo[cur_column()])))

# ── LMM loop ──────────────────────────────────────────────────────────────────
# Model: y ~ visit + (1|participant_id)
# Reference = V2. Contrasts: visitV4 (treatment), visitV5 (washout).
# FDR correction applied separately within each contrast.
run_lmm <- function(df, pathways) {
    results <- lapply(pathways, function(pw) {
        df$y <- df[[pw]]
        fit <- tryCatch(
            suppressWarnings(lmer(y ~ visit + (1 | participant_id),
                                  data = df, REML = FALSE)),
            error = function(e) NULL
        )
        if (is.null(fit)) return(NULL)
        coef_tab <- summary(fit)$coefficients
        rows <- grep("^visitV[0-9]", rownames(coef_tab))
        if (length(rows) == 0) return(NULL)

        desc <- pathway_lookup$description[pathway_lookup$pathway_id == pw]
        if (length(desc) == 0) desc <- pw

        lapply(rows, function(r) {
            p_col <- "Pr(>|t|)"
            if (!p_col %in% colnames(coef_tab)) return(NULL)
            tibble(
                pathway_id  = pw,
                description = desc,
                contrast    = sub("visit", "", rownames(coef_tab)[r]),
                estimate    = round(coef_tab[r, "Estimate"], 4),
                se          = round(coef_tab[r, "Std. Error"], 4),
                ci_low      = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
                ci_high     = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
                pval        = round(coef_tab[r, p_col], 5)
            )
        }) %>% bind_rows()
    })
    res_tbl <- bind_rows(results)
    if (nrow(res_tbl) == 0 || !"contrast" %in% names(res_tbl)) {
        return(tibble(pathway_id = character(), description = character(),
                      contrast = character(), estimate = numeric(), se = numeric(),
                      ci_low = numeric(), ci_high = numeric(), pval = numeric(),
                      qval = numeric(), sig = character()))
    }
    res_tbl %>%
        group_by(contrast) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        mutate(sig = case_when(
            pval < 0.001 ~ "***",
            pval < 0.01  ~ "**",
            pval < 0.05  ~ "*",
            TRUE         ~ ""
        )) %>%
        arrange(contrast, pval)
}

cat("\nRunning LMM — all placebo participants...\n")
res_all <- run_lmm(df_log, pathways_keep)

# ── Save results ───────────────────────────────────────────────────────────────
dir.create("results/microbiome/pathways_beam", recursive = TRUE, showWarnings = FALSE)

write.csv2(res_all, "results/microbiome/pathways_beam/lmm_results_all.csv",
           row.names = FALSE)

res_v4 <- res_all %>% filter(contrast == "V4")
res_v5 <- res_all %>% filter(contrast == "V5")
write.csv2(res_v4, "results/microbiome/pathways_beam/lmm_results_V4_vs_V2.csv",
           row.names = FALSE)
write.csv2(res_v5, "results/microbiome/pathways_beam/lmm_results_V5_vs_V2.csv",
           row.names = FALSE)

cat(sprintf("\nSignificant (p < 0.05) — V4 vs V2: %d | V5 vs V2: %d\n",
            sum(res_v4$pval < 0.05), sum(res_v5$pval < 0.05)))

# ── Compliance-adjusted LMMs ──────────────────────────────────────────────────
# Two separate sensitivity models:
#   Model B: y ~ visit + UrineSodium + (1|participant_id)
#   Model C: y ~ visit + noncompliant_days + (1|participant_id)
#            noncompliant_days = Total_NonCompliantDays from intervention.RDS
beam_labs_file <- "data/BEAM/lab_results.RDS"
beam_intv_file <- "data/BEAM/intervention.RDS"

if (file.exists(beam_labs_file)) {
    beam_labs <- readRDS(beam_labs_file) %>%
        rename(participant_id = ID)
    df_log <- df_log %>% left_join(beam_labs, by = c("participant_id", "visit"))
    cat(sprintf("\nLab data loaded.\n"))
    cat(sprintf("  UrineSodium available: %d / %d samples\n",
                sum(!is.na(df_log$UrineSodium)), nrow(df_log)))
}

if (file.exists(beam_intv_file)) {
    beam_intv <- readRDS(beam_intv_file) %>%
        rename(participant_id = ID) %>%
        select(participant_id, noncompliant_days = Total_NonCompliantDays)
    df_log <- df_log %>% left_join(beam_intv, by = "participant_id")
    cat(sprintf("  noncompliant_days available: %d / %d samples\n",
                sum(!is.na(df_log$noncompliant_days)), nrow(df_log)))
}

if (file.exists(beam_labs_file) || file.exists(beam_intv_file)) {

    run_lmm_cov <- function(df, pathways, covariate) {
        df_cov <- df %>% filter(!is.na(.data[[covariate]]))
        if (nrow(df_cov) < 6) {
            message("Too few samples with ", covariate, " — skipping")
            return(tibble(pathway_id=character(), description=character(),
                          contrast=character(), estimate=numeric(), se=numeric(),
                          ci_low=numeric(), ci_high=numeric(), pval=numeric(),
                          qval=numeric(), sig=character()))
        }
        results <- lapply(pathways, function(pw) {
            df_cov$y <- df_cov[[pw]]
            fml <- as.formula(paste0("y ~ visit + ", covariate, " + (1 | participant_id)"))
            fit <- tryCatch(
                suppressWarnings(lmer(fml, data = df_cov, REML = FALSE)),
                error = function(e) NULL
            )
            if (is.null(fit)) return(NULL)
            coef_tab <- summary(fit)$coefficients
            rows  <- grep("^visitV[0-9]", rownames(coef_tab))
            p_col <- "Pr(>|t|)"
            if (length(rows) == 0 || !p_col %in% colnames(coef_tab)) return(NULL)
            desc <- pathway_lookup$description[pathway_lookup$pathway_id == pw]
            if (length(desc) == 0) desc <- pw
            lapply(rows, function(r) {
                tibble(
                    pathway_id  = pw,
                    description = desc,
                    contrast    = sub("visit", "", rownames(coef_tab)[r]),
                    estimate    = round(coef_tab[r, "Estimate"], 4),
                    se          = round(coef_tab[r, "Std. Error"], 4),
                    ci_low      = round(coef_tab[r, "Estimate"] - 1.96 * coef_tab[r, "Std. Error"], 4),
                    ci_high     = round(coef_tab[r, "Estimate"] + 1.96 * coef_tab[r, "Std. Error"], 4),
                    pval        = round(coef_tab[r, p_col], 5)
                )
            }) %>% bind_rows()
        })
        res_tbl <- bind_rows(results)
        if (nrow(res_tbl) == 0 || !"contrast" %in% names(res_tbl)) {
            return(tibble(pathway_id=character(), description=character(),
                          contrast=character(), estimate=numeric(), se=numeric(),
                          ci_low=numeric(), ci_high=numeric(), pval=numeric(),
                          qval=numeric(), sig=character()))
        }
        res_tbl %>%
            group_by(contrast) %>%
            mutate(qval = p.adjust(pval, method = "fdr")) %>%
            ungroup() %>%
            mutate(sig = case_when(
                pval < 0.001 ~ "***",
                pval < 0.01  ~ "**",
                pval < 0.05  ~ "*",
                TRUE         ~ ""
            )) %>%
            arrange(contrast, pval)
    }

    if (any(!is.na(df_log$UrineSodium))) {
        cat("Running pathway LMM — adjusted for UrineSodium...\n")
        res_urine <- run_lmm_cov(df_log, pathways_keep, "UrineSodium")
        write.csv2(res_urine,
                   "results/microbiome/pathways_beam/lmm_results_adj_urine.csv",
                   row.names = FALSE)
        cat(sprintf("  Significant (p < 0.05) — V4: %d | V5: %d\n",
                    sum(res_urine$pval[res_urine$contrast == "V4"] < 0.05, na.rm = TRUE),
                    sum(res_urine$pval[res_urine$contrast == "V5"] < 0.05, na.rm = TRUE)))
    }

    if (any(!is.na(df_log$noncompliant_days))) {
        cat("Running pathway LMM — adjusted for noncompliant_days...\n")
        res_caps <- run_lmm_cov(df_log, pathways_keep, "noncompliant_days")
        write.csv2(res_caps,
                   "results/microbiome/pathways_beam/lmm_results_adj_noncompliance.csv",
                   row.names = FALSE)
        cat(sprintf("  Significant (p < 0.05) — V4: %d | V5: %d\n",
                    sum(res_caps$pval[res_caps$contrast == "V4"] < 0.05, na.rm = TRUE),
                    sum(res_caps$pval[res_caps$contrast == "V5"] < 0.05, na.rm = TRUE)))
    }

    message("Compliance-adjusted pathway LMMs done.")
} else {
    message("Lab/intervention files not found — skipping compliance-adjusted models.")
    message("  Expected: data/BEAM/lab_results.RDS, data/BEAM/intervention.RDS")
}

# ── Plot helpers ───────────────────────────────────────────────────────────────
truncate_label <- function(x, n = 35) {
    ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

fmt_pq <- function(p, q) {
    if (length(p) == 0 || is.na(p)) return("NA")
    paste0("p=", formatC(p, digits = 3, format = "g"))
}

make_plot_paired <- function(pw, df, res) {
    df$y <- df[[pw]]
    desc <- pathway_lookup$description[pathway_lookup$pathway_id == pw]
    if (length(desc) == 0) desc <- pw

    pv4 <- res$pval[res$pathway_id == pw & res$contrast == "V4"]
    qv4 <- res$qval[res$pathway_id == pw & res$contrast == "V4"]
    pv5 <- res$pval[res$pathway_id == pw & res$contrast == "V5"]
    qv5 <- res$qval[res$pathway_id == pw & res$contrast == "V5"]

    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(aes(color = visit), alpha = 0.8, size = 1.5) +
        scale_fill_manual(values = visit_colors) +
        scale_color_manual(values = visit_colors) +
        scale_x_discrete(labels = visit_labels) +
        theme_Publication() +
        theme(legend.position = "none",
              plot.title = element_text(size = rel(0.6), face = "bold", hjust = 0.5)) +
        labs(x = "", y = "log2(CPM + 1)",
             title    = truncate_label(desc),
             subtitle = paste0("V4: ", fmt_pq(pv4, qv4),
                               "  |  V5: ", fmt_pq(pv5, qv5)))
}

arrange_and_save <- function(plist, filename) {
    n  <- length(plist)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pl <- ggarrange(plotlist = plist,
                    labels   = LETTERS[seq_len(n)],
                    nrow     = nr,
                    ncol     = nc)
    ggsave(pl, filename = filename,
           width = nc * 3.5, height = nr * 3.5, limitsize = FALSE,
           device = cairo_pdf)
    invisible(pl)
}

# ── Plots — split by contrast and direction of effect ─────────────────────────
# V4 = treatment effect (V2 → V4); V5 = washout effect (V2 → V5).
# Within each contrast, pathways are split by direction (increased / decreased).
plot_group <- function(pw_set, filename) {
    if (length(pw_set) == 0) return(invisible(NULL))
    plist <- lapply(pw_set, function(pw) make_plot_paired(pw, df_log, res_all))
    arrange_and_save(plist, filename)
    message(sprintf("  Saved %d plots — %s", length(plist), basename(filename)))
}

v4_up   <- res_all %>% filter(contrast == "V4", pval < 0.05, estimate > 0) %>% arrange(pval) %>% pull(pathway_id)
v4_down <- res_all %>% filter(contrast == "V4", pval < 0.05, estimate < 0) %>% arrange(pval) %>% pull(pathway_id)
v5_up   <- res_all %>% filter(contrast == "V5", pval < 0.05, estimate > 0) %>% arrange(pval) %>% pull(pathway_id)
v5_down <- res_all %>% filter(contrast == "V5", pval < 0.05, estimate < 0) %>% arrange(pval) %>% pull(pathway_id)

cat(sprintf("\nV4 vs V2 — increased: %d pathways, decreased: %d pathways\n", length(v4_up), length(v4_down)))
cat(sprintf("V5 vs V2 — increased: %d pathways, decreased: %d pathways\n", length(v5_up), length(v5_down)))

plot_group(v4_up,   "results/microbiome/pathways_beam/lmm_plots_V4_increased.pdf")
plot_group(v4_down, "results/microbiome/pathways_beam/lmm_plots_V4_decreased.pdf")
plot_group(v5_up,   "results/microbiome/pathways_beam/lmm_plots_V5_increased.pdf")
plot_group(v5_down, "results/microbiome/pathways_beam/lmm_plots_V5_decreased.pdf")

message("Done. Results and plots written to results/microbiome/pathways_beam/")
