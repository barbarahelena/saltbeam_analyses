# HELIUS — the osmoadaptation hypothesis stated as a single test
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Scripts 6-8 answer the question with per-species scans: 868 models in script 7
# and ~1725 in each stratification. That is the wrong shape for the hypothesis,
# which is about a GROUP of taxa, not about any individual species. Stated
# properly it needs one test.
#
#   primary    MAP ~ log10(aggregate abundance of osmoresistant taxa) + Age +
#              Sex + EthnicityTot
#   secondary  the same on SBP and DBP, and the osmoresistant-minus-osmosensitive
#              contrast
#
# MAP is primary because it is the single summary of the three: it is defined as
# (SBP + 2*DBP)/3, and the three outcomes carry 2.0 effective independent tests
# between them, so treating them as three findings triple-counts one.
#
# NOT PRE-SPECIFIED. Every choice here — the core panel, class-breadth scoring,
# the >=2 cut, MAP as primary, this covariate set — was made after looking at
# this data. The FDR correction below covers the four tests reported and
# nothing else; it does not cover the analytic paths that led to them. The
# specification curve in 11_specification_curve.R is what addresses those, and
# it is the result to read alongside this one.
#
# The p-values below are also not independent: the contrast reuses the primary
# outcome and shares the osmoresistant term, and SBP/DBP/MAP are 2.0 effective
# outcomes, so four is an upper bound on a smaller real number. Benjamini-
# Hochberg over four is therefore mild for the reported set and says nothing at
# all about the search behind it.
#
# The per-species results from scripts 6-8 are exploratory — a scan that
# generates candidates, not a set of findings.
#
# Grouping follows gene_panel.R: osmoresistant carries >=2 distinct
# osmoadaptation mechanisms, osmosensitive at most 1.
#
# Section 1: Aggregate exposures
# Section 2: The primary test and its secondaries
# Section 3: Consistency across strata, and what the scan adds

library(tidyverse)
library(ggthemes)
library(ggsci)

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
out_dir      <- "results/1_helius/osmo_primary_test"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr      <- 0.10
covars          <- c("Age", "Sex", "EthnicityTot")
primary_outcome <- "MAP"
secondary_lm    <- c("SBP", "DBP")
n_reported      <- 4          # primary + 2 secondary outcomes + 1 contrast

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: AGGREGATE EXPOSURES
# ══════════════════════════════════════════════════════════════════════════════

genus_norm <- score_genera_by_class(
        file.path(assembly_dir, "saltgene_carriers_genus.csv")) %>%
    mutate(gen_norm = norm_genus(taxon)) %>%
    group_by(gen_norm) %>%
    summarise(osmo_score = max(osmo_score), .groups = "drop") %>%
    mutate(group = case_when(osmo_score >= osmo_cuts()$resistant ~ "osmoresistant",
                             osmo_score <= osmo_cuts()$sensitive ~ "osmosensitive",
                             TRUE ~ "intermediate"))

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep, , drop = FALSE]
df <- clin %>% filter(sampleID %in% keep)

species <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus), by = "mp_species") %>%
    mutate(gen_norm = norm_genus(mp_genus),
           prevalence = colMeans(ab > 0, na.rm = TRUE)[mp_species]) %>%
    inner_join(genus_norm, by = "gen_norm") %>%
    filter(prevalence >= detect_thr)

cat(sprintf("Participants: %d | species in scored genera at prevalence >=%.0f%%: %d\n",
            nrow(df), 100 * detect_thr, nrow(species)))
print(as.data.frame(species %>% count(group, name = "n_species")))

# one exposure per group: the summed relative abundance of its species
pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2
agg <- map_dfc(c("osmoresistant", "osmosensitive"), function(g) {
    cols <- species$mp_species[species$group == g]
    tibble(!!g := log10(rowSums(ab[, cols, drop = FALSE], na.rm = TRUE) + pseudo))
}) %>% mutate(sampleID = rownames(ab))

dd <- df %>% inner_join(agg, by = "sampleID")
cat(sprintf("\nAggregate exposures built on %d participants\n", nrow(dd)))
cat(sprintf("  osmoresistant load: mean %.2f (SD %.2f) log10 rel. abundance\n",
            mean(dd$osmoresistant), sd(dd$osmoresistant)))
cat(sprintf("  osmosensitive load: mean %.2f (SD %.2f)\n",
            mean(dd$osmosensitive), sd(dd$osmosensitive)))
cat(sprintf("  correlation between the two loads: r = %.2f\n",
            cor(dd$osmoresistant, dd$osmosensitive)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: THE PRIMARY TEST AND ITS SECONDARIES
# ══════════════════════════════════════════════════════════════════════════════

fit <- function(outcome, exposure, data = dd, cv = covars) {
    fm <- as.formula(paste(outcome, "~", paste(c(exposure, cv), collapse = " + ")))
    m <- lm(fm, data = data)
    cf <- coef(summary(m))[exposure, ]
    tibble(outcome = outcome, exposure = exposure, n = nobs(m),
           estimate = cf[1], se = cf[2], pval = cf[4],
           lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
}

# the contrast is one test: does the difference between the two loads matter
dd <- dd %>% mutate(load_contrast = osmoresistant - osmosensitive)

reported <- bind_rows(
    fit(primary_outcome, "osmoresistant") %>% mutate(role = "PRIMARY"),
    map_dfr(secondary_lm, ~ fit(.x, "osmoresistant")) %>% mutate(role = "secondary"),
    fit(primary_outcome, "load_contrast") %>% mutate(role = "secondary")
) %>%
    mutate(qval = p.adjust(pval, method = "BH"))

write.csv2(reported, file.path(out_dir, "reported_tests.csv"), row.names = FALSE)
cat(sprintf("\n=== %d reported tests (Benjamini-Hochberg; NOT pre-specified — see header) ===\n",
            n_reported))
print(as.data.frame(reported %>%
    select(role, outcome, exposure, n, estimate, lo, hi, pval, qval)))

cat("\nFor reference, the osmosensitive load on the same outcomes:\n")
print(as.data.frame(bind_rows(fit(primary_outcome, "osmosensitive"),
                              map_dfr(secondary_lm, ~ fit(.x, "osmosensitive"))) %>%
                        select(outcome, estimate, lo, hi, pval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: CONSISTENCY ACROSS STRATA, AND WHAT THE SCAN ADDS
# ══════════════════════════════════════════════════════════════════════════════

# Not further tests — the same single exposure, shown in each stratum, so the
# reader can see whether the primary result is stable or stratum-specific.
strat <- bind_rows(
    map_dfr(unique(na.omit(dd$EthnicityTot)), function(s) {
        d <- dd %>% filter(EthnicityTot == s)
        if (nrow(d) < 50) return(NULL)
        fit(primary_outcome, "osmoresistant", d, setdiff(covars, "EthnicityTot")) %>%
            mutate(stratum = as.character(s), by = "ethnicity")
    }),
    map_dfr(unique(na.omit(dd$Sex)), function(s) {
        d <- dd %>% filter(Sex == s)
        if (nrow(d) < 50) return(NULL)
        fit(primary_outcome, "osmoresistant", d, setdiff(covars, "Sex")) %>%
            mutate(stratum = as.character(s), by = "sex")
    })
)
write.csv2(strat, file.path(out_dir, "primary_by_stratum.csv"), row.names = FALSE)
cat("\nThe primary exposure within each stratum (consistency, not new tests):\n")
print(as.data.frame(strat %>% select(by, stratum, n, estimate, lo, hi, pval)))

plot_dat <- bind_rows(
    reported %>% filter(exposure == "osmoresistant") %>%
        transmute(panel = "Pre-specified", label = outcome, estimate, lo, hi, pval),
    reported %>% filter(exposure == "load_contrast") %>%
        transmute(panel = "Pre-specified", label = "MAP (resistant - sensitive)",
                  estimate, lo, hi, pval),
    strat %>% transmute(panel = paste0("By ", by), label = stratum, estimate, lo, hi, pval)
) %>% mutate(label = fct_rev(factor(label, levels = unique(label))))

p <- ggplot(plot_dat, aes(x = estimate, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi, colour = pval < 0.05), size = 0.5) +
    facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c("FALSE" = "grey45", "TRUE" = "#E64B35"),
                        labels = c("FALSE" = "p >= 0.05", "TRUE" = "p < 0.05"), name = NULL) +
    labs(x = "mmHg per log10 relative abundance of osmoresistant taxa", y = NULL,
         title = "The osmoadaptation hypothesis, stated as one test",
         subtitle = paste0("Aggregate abundance of taxa carrying >=2 osmoadaptation ",
                           "mechanisms, adjusted for age, sex and ethnicity.\n",
                           "MAP is the primary outcome; strata are shown for consistency, ",
                           "not as additional tests.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "primary_test.pdf"), p, width = 10, height = 6)

cat("\nDone.\n")
