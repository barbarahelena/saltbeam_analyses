# Shared cohort, panel and covariate construction for scripts/1_helius/4_hba1c/
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Every script in this folder sources this file, for the same reason
# 3_osmorich/gene_panel.R exists: the cohort filters and the log transform have
# to be identical across the folder or the adjustment ladder compares models
# fitted on different samples.
#
# The construction is the one 1a/1b_saltgenes_outcomes_helius use, so a number
# from this folder sits beside the profiling layer's own HbA1c results without
# a translation step: detector gate from scripts/profile_detectors.R, samples
# with >=10 of the gated panel detected, genes detected in >=10% of the visit's
# samples, log10 with a per-gene pseudocount of half that gene's smallest
# observed non-zero RPM.
#
# UNITS. HbA1c here is mmol/mol (IFCC), median 38, IQR 35-42. The profiling
# layer's figure labels call it "HbA1c (%)", which is wrong for this variable;
# a coefficient of 5 means 5 mmol/mol per log10 RPM, roughly 0.5 percentage
# points on the DCCT scale.
#
# SCOPE. HbA1c only, not DM. The folder's central question is what metformin
# adjustment does to the association, and metformin is prescribed for diabetes,
# so adjusting a DM model for it conditions on a consequence of the outcome.

library(tidyverse)

source("scripts/profile_detectors.R")
source("scripts/genome_size_controls.R")

min_genes_detected <- 10
detect_thr         <- 0.10
visits             <- c("baseline", "follow-up")

# NO ETHNICITY TERM, here or anywhere else in this project.
# HELIUS is multi-ethnic by design, and in it ethnicity sits upstream of diet,
# environment and the microbiome: conditioning on it removes the variation the
# exposure is made of. Where ethnic groups are compared, the analysis splits
# the cohort and fits within each group (2_profiling/5 and /6,
# 3_osmorich/8_metaphlan_species_stratified.R), which answers the question
# without putting ethnicity in a formula.
base_covars        <- c("Age", "Sex")

# ── Taxonomic covariates ──────────────────────────────────────────────────────
# Three competing explanations for a gene-HbA1c association that has nothing to
# do with osmoadaptation: the sample is dominated by Enterobacteriaceae (which
# carry most of the panel and expand with metformin), the sample is poor in
# species (so any gene's share of reads rises), or the whole community is
# shifted. Richness and Shannon come from the same MetaPhlAn table as the
# abundance, so they are available for every sequenced participant.
hba1c_controls <- function() {
    ab <- as.matrix(readRDS("data/HELIUS/shotgun_abundance.RDS"))
    tt <- readRDS("data/HELIUS/shotgun_taxtable.RDS")

    ent_sp <- tt$Species[tt$Family == "Enterobacteriaceae"]
    ent    <- rowSums(ab[, colnames(ab) %in% ent_sp, drop = FALSE], na.rm = TRUE)
    pse_sp <- tt$Species[tt$Phylum %in% c("Pseudomonadota", "Proteobacteria")]
    pse    <- rowSums(ab[, colnames(ab) %in% pse_sp, drop = FALSE], na.rm = TRUE)

    shan <- apply(ab, 1, function(p) {
        p <- p[p > 0]
        if (!length(p)) return(NA_real_)
        p <- p / sum(p)
        -sum(p * log(p))
    })

    tibble(sampleID = rownames(ab),
           ent_frac = ent,
           pse_frac = pse,
           richness = rowSums(ab > 0, na.rm = TRUE),
           shannon  = shan) %>%
        mutate(log_ent = log10(ent_frac + min(ent_frac[ent_frac > 0], na.rm = TRUE) / 2),
               log_pse = log10(pse_frac + min(pse_frac[pse_frac > 0], na.rm = TRUE) / 2)) %>%
        # Community average genome size: the quantity that replaces galE as the
        # control. A gene family's RPM is copies per cell over reads per cell,
        # so a shift to larger genomes dilutes every family at once and looks
        # like a coordinated change in the panel.
        left_join(community_genome_size(quiet = TRUE), by = "sampleID")
}

# ── Cohort, both visits, with the gated gene matrix attached ───────────────────
hba1c_cohort <- function(with_taxonomy = TRUE) {
    clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
        mutate(timepoint = factor(timepoint, levels = visits))

    genes_wide <- read_profile_counts("HELIUS", long = FALSE)
    gene_cols  <- profile_gene_gate(setdiff(names(genes_wide), "sampleID"))
    genes_wide <- genes_wide %>% select(all_of(c("sampleID", gene_cols)))

    df <- clin %>% inner_join(genes_wide, by = "sampleID")
    gm <- as.matrix(df[gene_cols]); gm[is.na(gm)] <- 0
    dropped <- sum(rowSums(gm > 0) < min_genes_detected)
    df <- df[rowSums(gm > 0) >= min_genes_detected, ]
    cat(sprintf("Cohort: %d visit-records (%d dropped for <%d genes detected)\n",
                nrow(df), dropped, min_genes_detected))

    if (with_taxonomy) {
        df <- df %>%
            mutate(ID = as.character(ID)) %>%
            left_join(hba1c_controls(), by = "sampleID") %>%
            left_join(assembly_quality(quiet = TRUE), by = "ID")
        cat(sprintf("Control covariates matched: taxonomy %d, genome size %d, assembly %d of %d records\n",
                    sum(!is.na(df$log_ent)), sum(!is.na(df$log_ags)),
                    sum(!is.na(df$mean_completeness)), nrow(df)))
    }
    attr(df, "gene_cols") <- gene_cols
    df
}

# ── One visit, with the log-transformed genes that pass detection there ────────
# Prevalence is judged within the visit, so a gene can enter at one visit and
# not the other; the ladder scripts report the kept set per visit.
hba1c_visit <- function(df, visit, floor = detect_thr) {
    gene_cols <- attr(df, "gene_cols")
    d <- df %>% filter(timepoint == visit)
    prev <- colSums(as.matrix(d[gene_cols]) > 0, na.rm = TRUE) / nrow(d)
    keep <- names(prev)[prev >= floor]

    m <- as.matrix(d[keep]); m[is.na(m)] <- 0
    ps <- apply(m, 2, function(x) { nz <- x[x > 0]; if (length(nz)) min(nz) / 2 else NA_real_ })
    ps[is.na(ps)] <- min(ps, na.rm = TRUE)
    lg <- log10(sweep(m, 2, ps, "+"))
    colnames(lg) <- paste0("log_", keep)

    d <- bind_cols(d, as_tibble(lg))
    attr(d, "genes") <- keep
    d
}

# ── The adjustment ladder every script in the folder uses ──────────────────────
# Each rung adds the explanation named, and keeps what the rungs below it
# already hold, so a coefficient that shrinks between two rungs names the
# variable responsible.
hba1c_ladder <- function() {
    list(
        `unadjusted`    = character(),
        `age/sex`       = base_covars,
        `+ BMI`         = c(base_covars, "BMI"),
        `+ metformin`   = c(base_covars, "BMI", "Metformin"),
        # Genome size and assembly quality together: the community's average
        # genome size, and for this participant's own bins how large, how
        # complete and how many. These are the control variables that replace
        # galE, so the rung carries all four.
        `+ genome size` = c(base_covars, "BMI", "log_ags", "mean_genome_size",
                            "mean_completeness", "n_bins_hq"),
        `+ taxonomy`    = c(base_covars, "BMI", "log_ent", "richness"),
        `full`          = c(base_covars, "BMI", "Metformin", "log_ags",
                            "mean_genome_size", "mean_completeness",
                            "n_bins_hq", "log_ent", "richness")
    )
}

# One gene, one outcome, one rung. Returns NULL when the rung cannot be fitted,
# so a missing covariate drops that cell instead of failing the script.
fit_rung <- function(d, gene, covars, outcome = "HbA1c", binary = FALSE) {
    dd <- d %>%
        select(y = all_of(outcome), x = all_of(paste0("log_", gene)), any_of(covars)) %>%
        drop_na()
    if (nrow(dd) < 30) return(NULL)
    form <- reformulate(c("x", intersect(covars, names(dd))), "y")
    fit <- tryCatch(
        if (binary) glm(form, data = dd, family = binomial) else lm(form, data = dd),
        error = function(e) NULL)
    if (is.null(fit) || !"x" %in% rownames(summary(fit)$coefficients)) return(NULL)
    ct <- summary(fit)$coefficients["x", ]
    tibble(gene = gene, n = nrow(dd), estimate = ct[[1]], se = ct[[2]], pval = ct[[4]])
}

# Cheverud-Nyholt effective number of independent tests; shrinks toward 1 as
# the columns become collinear.
meff <- function(M) {
    ev <- eigen(cor(M), only.values = TRUE)$values
    m  <- ncol(M)
    1 + (m - 1) * (1 - var(ev) / m)
}

theme_Publication <- function(base_size = 14, base_family = "sans") {
    library(grid)
    library(ggthemes)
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
