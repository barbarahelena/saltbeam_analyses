# Baseline 24h urine sodium vs osmoadaptation genes — BEAM V2
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Question: at baseline (habitual diet, before any intervention), is
# measured sodium intake — 24h urinary sodium excretion — associated with gut
# microbial osmoadaptation gene abundance? Objective counterpart of the
# FFQ-sodium analysis in HELIUS (4_helius/1_profiling/7_saltgenes_diet_helius_baseline.R),
# since FFQs miss discretionary (cooking / table) salt.
#
# Design: one row per participant, V2 only (both treatment groups — V2 is
# pre-intervention).
#   exposures = urine_na_24h  = 24h urine sodium excretion (mmol/24h)
#                             = UrineSodium (mmol/L, lab_results.RDS)
#                               x 24h volume (mL, urinesamples.RDS) / 1000
#               urine_na_creat = urine Na/creatinine ratio (mol/mol) —
#                               insensitive to under-/over-collection
#   NB: UrineSodium itself is a concentration, not an excretion — on its own
#   it mostly reflects how much the participant drank.
#   outcomes  = per-gene log10 abundance, gene_load, gene_richness — same
#               transforms as 3_saltgenes_persample.R / 6_bp_saltgenes_load.R,
#               gene panel re-derived within BEAM V2 (>=10% detection)
#   models    = lm(y ~ exposure_z), unadjusted, AND
#               lm(y ~ exposure_z + Age + Sex + BMI), adjusted — both on
#               the same complete-case sample
#   The single PPI user (BEAM_909, from free-text history) is excluded
#   rather than adjusted for — a one-person indicator is equivalent.
#   n ~ 20, so this is exploratory: FDR per model x exposure across genes.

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

fmt_p <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.001) return("<0.001")
    format(round(p, 3), nsmall = 3)
}

out_dir <- "results/2_trials/combined/saltgenes_urinesodium_beam"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1 — LOAD & MATCH (V2 ONLY)
# ══════════════════════════════════════════════════════════════════════════════

demo <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    group_by(ID) %>%
    summarise(
        Age = first(Age), Sex = first(Sex),
        BMI = first(V1_Weight) / (first(V1_Height) / 100)^2,
        PPI = if_else(any(grepl("prazol", History_List, ignore.case = TRUE)), "Yes", "No"),
        .groups = "drop"
    )

urine <- readRDS("data/BEAM/lab_results.RDS") %>%
    filter(visit == "V2") %>%
    select(ID, UrineSodium, UrineCreat) %>%
    inner_join(readRDS("data/BEAM/urinesamples.RDS") %>%
                   filter(visit == "V2") %>% select(ID, Volume),
               by = "ID") %>%
    mutate(urine_na_24h    = UrineSodium * Volume / 1000,
           urine_creat_24h = UrineCreat  * Volume / 1000,
           urine_na_creat  = UrineSodium / UrineCreat)

genes_wide <- read_tsv("data/BEAM/profile_gene_counts.tsv", show_col_types = FALSE) %>%
    pivot_longer(-gene, names_to = "sample_id", values_to = "value") %>%
    pivot_wider(names_from = gene, values_from = value) %>%
    filter(str_ends(sample_id, "_V2")) %>%
    mutate(ID = str_remove(sample_id, "_V2$"))
min_precision <- 0.7
genes_low_prec <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond", family %in% names(genes_wide), precision < min_precision) %>%
    pull(family)
genes_wide    <- genes_wide %>% select(-all_of(genes_low_prec))
gene_cols_all <- setdiff(names(genes_wide), c("sample_id", "ID"))
cat(sprintf("Dropped %d gene(s) with DIAMOND precision < %.1f: %s\n", length(genes_low_prec),
            min_precision, paste(sort(genes_low_prec), collapse = ", ")))
cat(sprintf("Gene panel after precision filter: %d\n", length(gene_cols_all)))
genes_wide[gene_cols_all][is.na(genes_wide[gene_cols_all])] <- 0

df <- demo %>%
    inner_join(urine, by = "ID") %>%
    inner_join(genes_wide, by = "ID")
cat(sprintf("BEAM V2 participants with 24h urine + gene profile: %d\n", nrow(df)))

if (any(df$PPI == "Yes")) {
    cat(sprintf("Excluding PPI user(s): %s\n", paste(df$ID[df$PPI == "Yes"], collapse = ", ")))
    df <- df %>% filter(PPI == "No")
}

cat("\n24h urine at V2:\n")
print(summary(df %>% select(Volume, UrineSodium, urine_na_24h, urine_creat_24h, urine_na_creat)))
cat(sprintf("24h sodium excretion: median %.0f mmol/24h (~%.1f g salt/day)\n",
            median(df$urine_na_24h, na.rm = TRUE), median(df$urine_na_24h, na.rm = TRUE) * 58.44 / 1000))

# ── Gene panel + transforms ────────────────────────────────────────────────────
detect_thr <- 0.10
gene_prev <- colMeans(as.matrix(df[gene_cols_all]) > 0)
gene_keep <- names(gene_prev)[gene_prev >= detect_thr]
cat(sprintf("\nGenes passing detection filter (>=%.0f%% of samples): %d / %d\n",
            detect_thr * 100, length(gene_keep), length(gene_cols_all)))

gene_mat <- as.matrix(df[gene_keep])
log_pseudo <- apply(gene_mat, 2, function(x) {
    nz <- x[x > 0]
    if (length(nz)) min(nz) / 2 else NA_real_
})
log_pseudo[is.na(log_pseudo)] <- min(log_pseudo, na.rm = TRUE)
log_mat <- log10(sweep(gene_mat, 2, log_pseudo, "+"))
colnames(log_mat) <- paste0("log_", gene_keep)

load_raw <- rowSums(gene_mat)
df <- df %>%
    bind_cols(as_tibble(log_mat)) %>%
    mutate(gene_load     = log10(load_raw + min(load_raw[load_raw > 0]) / 2),
           gene_richness = rowSums(gene_mat > 0))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2 — MODELS
# ══════════════════════════════════════════════════════════════════════════════

exposures <- c(
    urine_na_24h   = "24h urine sodium (mmol/24h)",
    urine_na_creat = "Urine Na/creatinine (mol/mol)"
)
gene_outcomes    <- paste0("log_", gene_keep)
summary_outcomes <- c("gene_load", "gene_richness")

covariates <- list(
    unadjusted = character(0),
    adjusted   = c("Age", "Sex", "BMI")
)
all_covariates <- covariates$adjusted

# model: y ~ exposure_z [+ Age + Sex + BMI] ; key term: exposure_z (per SD).
# Complete-case filter always on all covariates, so n matches across models.
fit_model <- function(outcome, exposure, covars) {
    d <- df
    d$y <- d[[outcome]]
    d$x <- d[[exposure]]
    d   <- d %>% drop_na(y, x, all_of(all_covariates))
    if (nrow(d) < 10) return(NULL)
    d$x <- as.numeric(scale(d$x))
    ct <- summary(lm(reformulate(c("x", covars), response = "y"), data = d))$coefficients
    tibble(n = nrow(d), estimate = ct["x", "Estimate"], se = ct["x", "Std. Error"],
           pval = ct["x", "Pr(>|t|)"])
}

res <- expand_grid(model = names(covariates), exposure = names(exposures),
                   outcome = c(summary_outcomes, gene_outcomes)) %>%
    mutate(fit = pmap(list(model, exposure, outcome), function(m, ex, oc)
        fit_model(oc, ex, covariates[[m]]))) %>%
    unnest(fit) %>%
    mutate(outcome_type = if_else(outcome %in% summary_outcomes, "summary", "gene"),
           gene = str_remove(outcome, "^log_"))

res <- bind_rows(
    res %>% filter(outcome_type == "gene") %>% group_by(model, exposure),
    res %>% filter(outcome_type == "summary") %>% group_by(model, outcome)
) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(ci_low  = round(estimate - 1.96 * se, 4),
           ci_high = round(estimate + 1.96 * se, 4),
           estimate = round(estimate, 4), se = round(se, 4),
           pval = round(pval, 5), qval = round(qval, 5),
           sig = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**",
                           pval < 0.05 ~ "*", TRUE ~ "")) %>%
    select(model, exposure, outcome, outcome_type, gene, n, estimate, se,
           ci_low, ci_high, pval, qval, sig) %>%
    arrange(exposure, outcome_type, gene, desc(model))

write.csv2(res, file.path(out_dir, "lm_urinesodium_saltgenes_v2.csv"), row.names = FALSE)
cat("\nResults:\n")
print(res %>% select(model, exposure, outcome, n, estimate, ci_low, ci_high, pval, qval, sig),
      n = Inf)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3 — PLOTS
# ══════════════════════════════════════════════════════════════════════════════

# ── Heatmap: gene x exposure, unadjusted vs adjusted ───────────────────────────
model_labels <- c(unadjusted = "Unadjusted", adjusted = "Adjusted (Age, Sex, BMI)")
hm <- res %>%
    mutate(row = if_else(outcome_type == "gene", gene, outcome),
           signed_logp = sign(estimate) * -log10(pval),
           exposure = factor(exposure, levels = names(exposures)),
           panel = factor(model_labels[model], levels = model_labels))
row_order <- c(summary_outcomes, sort(gene_keep, decreasing = TRUE))
hm <- hm %>% mutate(row = factor(row, levels = rev(row_order)))
lim <- max(abs(hm$signed_logp), na.rm = TRUE)

p_hm <- ggplot(hm, aes(x = exposure, y = row, fill = signed_logp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sig), size = 3, vjust = 0.75) +
    scale_fill_gradientn(colours = c("#2166AC", "#F7F7F7", "#B2182B"), limits = c(-lim, lim),
                         name = "sign(β) × -log10(p)") +
    scale_x_discrete(labels = exposures) +
    facet_grid(~ panel) +
    labs(x = "", y = "",
         title = "Baseline 24h urine sodium x osmoadaptation genes — BEAM V2",
         subtitle = sprintf("n = %d   * p<0.05   ** p<0.01   *** p<0.001", max(res$n))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          panel.grid = element_blank(), legend.key.width = unit(1.2, "cm"))
ggsave(file.path(out_dir, "heatmap_urinesodium_saltgenes_v2.pdf"), p_hm,
       width = 8, height = 0.35 * length(row_order) + 4, device = cairo_pdf)

# ── Scatter: 24h urine sodium vs each outcome ──────────────────────────────────
make_scatter <- function(outcome) {
    r <- res %>% filter(model == "adjusted", exposure == "urine_na_24h", outcome == !!outcome)
    ggplot(df, aes(x = urine_na_24h, y = .data[[outcome]])) +
        geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey30",
                    fill = "grey70", alpha = 0.3, linewidth = 0.8) +
        geom_point(colour = "grey30", size = 1.6, alpha = 0.7) +
        labs(title = str_remove(outcome, "^log_"),
             subtitle = sprintf("adjusted p = %s", fmt_p(r$pval)),
             x = "24h urine sodium (mmol/24h)",
             y = if (outcome %in% gene_outcomes) "log10 gene abundance" else outcome) +
        theme_Publication()
}
plist <- map(c(summary_outcomes, gene_outcomes), make_scatter)
nc <- 4
nr <- ceiling(length(plist) / nc)
ggsave(file.path(out_dir, "scatter_urinesodium_saltgenes_v2.pdf"),
       ggarrange(plotlist = plist, labels = LETTERS[seq_along(plist)], nrow = nr, ncol = nc),
       width = nc * 4, height = nr * 4, limitsize = FALSE, device = cairo_pdf)

message(sprintf("\nDone. Results written to %s/", out_dir))
