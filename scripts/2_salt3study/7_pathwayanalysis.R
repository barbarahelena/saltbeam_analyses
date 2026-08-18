# Linear mixed models for HUMAnN metabolic pathways — SALT-3
# Barbara Verhaar, bjh.verhaar@gmail.com
# Tests change in pathway abundance from LSD to HSD (RPK values, log2-transformed)
# Three analyses: (1) all participants, (2) eGFR ≥60 ml/min only, (3) eGFR <60 ml/min only
# eGFR grouping is based on screening (baseline) eGFR — fixed per participant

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
            plot.subtitle    = element_text(hjust = 0.5, size = rel(0.7)),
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

# ── Demographics ───────────────────────────────────────────────────────────────
# Screening eGFR — fixed baseline kidney-function group per participant
egfr_baseline <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit == "screening") %>%
    select(participant_id, eGFR)

demo <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
    filter(visit %in% c("HSD", "LSD"), !is.na(sample_id)) %>%
    left_join(egfr_baseline, by = "participant_id") %>%
    mutate(
        egfr_group = case_when(
            eGFR >= 60 ~ "≥60 ml/min",
            eGFR <  60 ~ "<60 ml/min"
        ) %>% factor(levels = c("≥60 ml/min", "<60 ml/min")),
        visit = factor(visit, levels = c("LSD", "HSD"))
    )

# ── HUMAnN pathway table ───────────────────────────────────────────────────────
# Keep only pathway-level (unstratified) rows.
# Stratified rows contain "|" (e.g. "PWY|g__Genus.s__Species").
# Drop UNMAPPED and UNINTEGRATED — not metabolic pathways.
pw_raw <- read_tsv("data/processed_data/humann_salt.txt", show_col_types = FALSE)

pw_clean <- pw_raw %>%
    filter(!grepl("\\|", Pathway),
           !Pathway %in% c("UNMAPPED", "UNINTEGRATED"))

cat(sprintf("Pathways after removing stratified rows: %d\n", nrow(pw_clean)))

# Build a lookup: pathway_id → human-readable description
# Format is "PWY-ID: full description"
pathway_lookup <- tibble(
    pathway_id  = sub(":.*", "", pw_clean$Pathway) %>% trimws(),
    description = sub("^[^:]+:\\s*", "", pw_clean$Pathway) %>% trimws()
)

# Pivot to samples × pathways, using pathway ID as column name
pw_long <- pw_clean %>%
    mutate(pathway_id = sub(":.*", "", Pathway) %>% trimws()) %>%
    select(-Pathway) %>%
    pivot_longer(-pathway_id, names_to = "sample_id", values_to = "rpk") %>%
    pivot_wider(names_from = pathway_id, values_from = rpk, values_fill = 0)

# ── Join and restrict to paired samples ───────────────────────────────────────
df_all <- demo %>%
    inner_join(pw_long, by = "sample_id") %>%
    group_by(participant_id) %>%
    filter(n_distinct(visit) == 2) %>%
    ungroup()

cat(sprintf("Participants with paired HSD/LSD pathway samples: %d\n",
            n_distinct(df_all$participant_id)))
cat("N per eGFR group:\n")
print(table(unique(df_all[, c("participant_id", "egfr_group")])$egfr_group))

pathway_cols <- pathway_lookup$pathway_id

# ── Prevalence filter ──────────────────────────────────────────────────────────
# OR logic per diet: keep pathways with CPM > abund_thr in ≥20% of samples
# in at least one diet.
abund_thr <- 25      # minimum CPM to count as detected
prev_thr  <- 0.30

prev_in_diet <- function(df_sub, pw) {
    sum(df_sub[[pw]] > abund_thr, na.rm = TRUE) / nrow(df_sub) >= prev_thr
}

lsd_all <- df_all %>% filter(visit == "LSD")
hsd_all <- df_all %>% filter(visit == "HSD")

pass_all <- vapply(pathway_cols,
                   function(pw) prev_in_diet(lsd_all, pw) | prev_in_diet(hsd_all, pw),
                   logical(1))
pathways_keep <- pathway_cols[pass_all]
cat(sprintf("\nPathways after prevalence filter (combined, OR across diets): %d / %d\n",
            length(pathways_keep), length(pathway_cols)))

# Subgroup filter: OR across diets within each group, AND across both groups.
lsd_ge60 <- df_all %>% filter(visit == "LSD", egfr_group == "≥60 ml/min")
hsd_ge60 <- df_all %>% filter(visit == "HSD", egfr_group == "≥60 ml/min")
lsd_lt60 <- df_all %>% filter(visit == "LSD", egfr_group == "<60 ml/min")
hsd_lt60 <- df_all %>% filter(visit == "HSD", egfr_group == "<60 ml/min")

pass_ge60 <- vapply(pathway_cols,
                    function(pw) prev_in_diet(lsd_ge60, pw) | prev_in_diet(hsd_ge60, pw),
                    logical(1))
pass_lt60 <- vapply(pathway_cols,
                    function(pw) prev_in_diet(lsd_lt60, pw) | prev_in_diet(hsd_lt60, pw),
                    logical(1))
pathways_keep_subgroup <- pathway_cols[pass_ge60 & pass_lt60]
cat(sprintf("Pathways after prevalence filter (subgroups, OR per diet AND per group): %d / %d\n",
            length(pathways_keep_subgroup), length(pathway_cols)))

# ── Log-transform ──────────────────────────────────────────────────────────────
# log2(CPM + pseudocount), per pathway: half that pathway's own smallest
# observed non-zero CPM value, rather than one constant (e.g. 1) shared
# across pathways of very different typical abundance.
pathways_log <- union(pathways_keep, pathways_keep_subgroup)
pathway_pseudo <- vapply(pathways_log, function(pw) {
    nz <- df_all[[pw]][df_all[[pw]] > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
}, numeric(1))
pathway_pseudo[is.na(pathway_pseudo)] <- min(pathway_pseudo, na.rm = TRUE)

df_log <- df_all %>%
    mutate(across(all_of(pathways_log), ~ log2(. + pathway_pseudo[cur_column()])))

# ── Join covariates (compliance + stool consistency) ──────────────────────────
labs <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit %in% c("HSD", "LSD")) %>%
    select(sample_id, ur24_sodium)

df_log <- df_log %>%
    left_join(labs, by = "sample_id")

cat(sprintf("\nUrine sodium available: %d / %d samples (missing = %d)\n",
            sum(!is.na(df_log$ur24_sodium)), nrow(df_log),
            sum(is.na(df_log$ur24_sodium))))

# ── LMM loop ──────────────────────────────────────────────────────────────────
# Model: y ~ visit + ur24_sodium + (1|participant_id)
# ur24_sodium: compliance covariate (actual salt intake)
run_lmm <- function(df, pathways) {
    results <- lapply(pathways, function(pw) {
        df$y <- df[[pw]]
        fit <- tryCatch(
            suppressWarnings(lmer(y ~ visit + ur24_sodium + (1 | participant_id),
                                  data = df, REML = FALSE)),
            error = function(e) NULL
        )
        if (is.null(fit)) return(NULL)
        coef_tab <- summary(fit)$coefficients
        desc <- pathway_lookup$description[pathway_lookup$pathway_id == pw]
        if (length(desc) == 0) desc <- pw
        tibble(
            pathway_id  = pw,
            description = desc,
            estimate    = round(coef_tab[2, 1], 4),
            se          = round(coef_tab[2, 2], 4),
            ci_low      = round(coef_tab[2, 1] - 1.96 * coef_tab[2, 2], 4),
            ci_high     = round(coef_tab[2, 1] + 1.96 * coef_tab[2, 2], 4),
            pval        = round(coef_tab[2, 5], 5)
        )
    })
    bind_rows(results) %>%
        mutate(sig = case_when(
            pval < 0.001 ~ "***",
            pval < 0.01  ~ "**",
            pval < 0.05  ~ "*",
            TRUE         ~ ""
        )) %>%
        arrange(pval)
}

add_directional_fdr <- function(res) {
    res %>%
        mutate(direction = if_else(estimate > 0, "increased", "decreased")) %>%
        group_by(direction) %>%
        mutate(qval = p.adjust(pval, method = "fdr")) %>%
        ungroup() %>%
        select(-direction) %>%
        arrange(pval)
}

cat("\nRunning LMM — all participants...\n")
res_all <- run_lmm(df_log, pathways_keep) %>% add_directional_fdr()

cat("Running LMM — eGFR ≥60 ml/min only...\n")
res_ge60 <- run_lmm(df_log %>% filter(egfr_group == "≥60 ml/min"),
                    pathways_keep_subgroup) %>% add_directional_fdr()

cat("Running LMM — eGFR <60 ml/min only...\n")
res_lt60 <- run_lmm(df_log %>% filter(egfr_group == "<60 ml/min"),
                    pathways_keep_subgroup) %>% add_directional_fdr()

# ── Save results ───────────────────────────────────────────────────────────────
dir.create("results/microbiome/pathways", recursive = TRUE, showWarnings = FALSE)
write.csv2(res_all,   "results/microbiome/pathways/lmm_pathways_all.csv",         row.names = FALSE)
write.csv2(res_ge60,  "results/microbiome/pathways/lmm_pathways_egfr_ge60.csv",   row.names = FALSE)
write.csv2(res_lt60,  "results/microbiome/pathways/lmm_pathways_egfr_lt60.csv",   row.names = FALSE)

cat(sprintf("\nSignificant (p < 0.05) — all: %d | eGFR ≥60 ml/min: %d | eGFR <60 ml/min: %d\n",
            sum(res_all$pval  < 0.05),
            sum(res_ge60$pval < 0.05),
            sum(res_lt60$pval < 0.05)))

# ── Plot helper ────────────────────────────────────────────────────────────────
# Truncate long pathway descriptions for plot titles.
truncate_label <- function(x, n = 35) {
    ifelse(nchar(x) > n, paste0(substr(x, 1, n), "..."), x)
}

make_plot_paired <- function(pw, label, df, pval, qval) {
    df$y <- df[[pw]]
    ggplot(df, aes(x = visit, y = y)) +
        geom_boxplot(aes(fill = visit), alpha = 0.4, outlier.shape = NA,
                     width = 0.5, color = "grey30") +
        geom_line(aes(group = participant_id), color = "grey50",
                  alpha = 0.5, linewidth = 0.4) +
        geom_point(aes(color = visit), alpha = 0.8, size = 1.5) +
        scale_fill_d3() +
        scale_color_d3() +
        scale_x_discrete(labels = c("LSD" = "Low-salt", "HSD" = "High-salt")) +
        theme_Publication() +
        theme(legend.position = "none",
              plot.title = element_text(size = rel(0.6), face = "bold", hjust = 0.5)) +
        labs(x = "Diet", y = "log2(CPM + 1)",
             title    = truncate_label(label),
             subtitle = paste0("p = ", formatC(pval, digits = 3, format = "g")))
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

# ── Plots — split by direction of effect (HSD vs LSD) ─────────────────────────
# estimate > 0 = higher on HSD; estimate < 0 = lower on HSD.
# Applied separately for all participants, eGFR ≥60 ml/min, and eGFR <60 ml/min.
plot_group <- function(res_sub, df_sub, filename) {
    if (nrow(res_sub) == 0) return(invisible(NULL))
    plist <- lapply(seq_len(nrow(res_sub)), function(i)
        make_plot_paired(res_sub$pathway_id[i], res_sub$description[i],
                         df_sub, res_sub$pval[i], res_sub$qval[i]))
    arrange_and_save(plist, filename)
    message(sprintf("  Saved %d plots — %s", nrow(res_sub), basename(filename)))
}

df_ge60 <- df_log %>% filter(egfr_group == "≥60 ml/min")
df_lt60 <- df_log %>% filter(egfr_group == "<60 ml/min")

# All participants
all_up   <- res_all %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
all_down <- res_all %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("\nAll — increased on HSD: %d, decreased on HSD: %d\n",
            nrow(all_up), nrow(all_down)))
plot_group(all_up,   df_log, "results/microbiome/pathways/lmm_plots_all_increased.pdf")
plot_group(all_down, df_log, "results/microbiome/pathways/lmm_plots_all_decreased.pdf")

# eGFR ≥60 ml/min
ge60_up   <- res_ge60 %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
ge60_down <- res_ge60 %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("eGFR ≥60 ml/min — increased: %d, decreased: %d\n", nrow(ge60_up), nrow(ge60_down)))
plot_group(ge60_up,   df_ge60, "results/microbiome/pathways/lmm_plots_egfr_ge60_increased.pdf")
plot_group(ge60_down, df_ge60, "results/microbiome/pathways/lmm_plots_egfr_ge60_decreased.pdf")

# eGFR <60 ml/min
lt60_up   <- res_lt60 %>% filter(pval < 0.05, estimate > 0) %>% arrange(pval)
lt60_down <- res_lt60 %>% filter(pval < 0.05, estimate < 0) %>% arrange(pval)
cat(sprintf("eGFR <60 ml/min — increased: %d, decreased: %d\n", nrow(lt60_up), nrow(lt60_down)))
plot_group(lt60_up,   df_lt60, "results/microbiome/pathways/lmm_plots_egfr_lt60_increased.pdf")
plot_group(lt60_down, df_lt60, "results/microbiome/pathways/lmm_plots_egfr_lt60_decreased.pdf")

message("Done. Results and plots written to results/microbiome/pathways/")
