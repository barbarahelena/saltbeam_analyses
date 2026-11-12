# HELIUS — bundling the panel into functional mechanisms, including BCCT
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The class map splits osmoadaptation by gene family and by transport
# superfamily, which separates routes to the same physiological end. Getting
# glycine betaine into the cell is one mechanism whether it arrives via an ABC
# transporter (OpuA, ProU), a BCCT-family secondary transporter (BetL, and the
# QacT/ProP/BetT families the panel lacks), or synthesis from choline (BetA).
#
# This script scores genera under four groupings and asks whether any of it
# changes the answer:
#   S1 class map        6 classes, as used in scripts 7-13
#   S2 betaine bundled  5 — synthesis and transport of betaine merged
#   S3 solute vs ion    2 — organic osmolyte acquisition vs ion homeostasis
#   S4 BCCT separated   betaine split by superfamily, so the BCCT route is
#                       visible on its own rather than merged into ABC
#   S5 no K+ transport  potassium dropped entirely, leaving only the machinery
#                       specific to osmotic adaptation. K+ uptake via Trk/Ktr is
#                       general ion homeostasis present in most bacteria
#                       (trkA 75% of genera), so it carries little
#                       discriminating information here — though it is also the
#                       genuine first response to osmotic upshock, so dropping
#                       it removes real biology as well as noise.
#
# What the carriage rates say before any of this is run: the panel is dominated
# by potassium transport (trkA 75% of genera, ktrA 50%), betaine transport is
# rare (opuAA/opuAB 4%, betL and proX 1.3%), and ectoine never fires at all
# (ectA, ectC: 0 carrier genera). So a breadth score is mostly recording
# "has K+ transport" plus the occasional rarer module, and bundling can only
# redistribute a signal that is already concentrated in one class.
#
# Section 1: The four groupings
# Section 2: How each scores the genera
# Section 3: Does the primary test change?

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
out_dir      <- "results/1_helius/osmo_mechanism_bundling"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

detect_thr <- 0.10
covars     <- c("Age", "Sex", "EthnicityTot")
outcomes   <- c("MAP", "SBP", "DBP")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: THE FOUR GROUPINGS
# ══════════════════════════════════════════════════════════════════════════════

# Superfamily assignment for the betaine-related families actually emitted.
# betL is the panel's only BCCT-family member; QacT (L. plantarum), ProP and
# BetT are BCCT/secondary routes the panel does not contain at all.
bundles <- tribble(
    ~gene,    ~S1_class,                   ~S2_betaine,            ~S3_broad,            ~S4_bcct,             ~S5_noK,
    "betA",   "Glycine betaine synthesis", "Betaine (any route)",  "Organic osmolyte",   "Betaine synthesis",  "Betaine",
    "betL",   "Glycine betaine transport", "Betaine (any route)",  "Organic osmolyte",   "Betaine BCCT",       "Betaine",
    "opuAA",  "Glycine betaine transport", "Betaine (any route)",  "Organic osmolyte",   "Betaine ABC",        "Betaine",
    "opuAB",  "Glycine betaine transport", "Betaine (any route)",  "Organic osmolyte",   "Betaine ABC",        "Betaine",
    "proX",   "Glycine betaine transport", "Betaine (any route)",  "Organic osmolyte",   "Betaine ABC",        "Betaine",
    "otsA",   "Trehalose",                 "Trehalose",            "Organic osmolyte",   "Trehalose",          "Trehalose",
    "otsB",   "Trehalose",                 "Trehalose",            "Organic osmolyte",   "Trehalose",          "Trehalose",
    "ectA",   "Ectoine",                   "Ectoine",              "Organic osmolyte",   "Ectoine",            "Ectoine",
    "ectC",   "Ectoine",                   "Ectoine",              "Organic osmolyte",   "Ectoine",            "Ectoine",
    "kdpA",   "Potassium transport",       "Potassium transport",  "Ion homeostasis",    "Potassium transport", NA,
    "ktrA",   "Potassium transport",       "Potassium transport",  "Ion homeostasis",    "Potassium transport", NA,
    "trkA",   "Potassium transport",       "Potassium transport",  "Ion homeostasis",    "Potassium transport", NA,
    "nhaA",   "Na+/H+ antiport",           "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport",
    "mrpB",   "Na+/H+ antiport",           "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport",
    "mrpE",   "Na+/H+ antiport",           "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport",
    "mrpF",   "Na+/H+ antiport",           "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport",
    "mrpG",   "Na+/H+ antiport",           "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport",
    "mrpA_mrpB_fused", "Na+/H+ antiport",  "Na+/H+ antiport",      "Ion homeostasis",    "Na+/H+ antiport",    "Na+/H+ antiport"
)

schemes <- c(S1_class = "S1 class map (6)", S2_betaine = "S2 betaine bundled (5)",
             S3_broad = "S3 solute vs ion (2)", S4_bcct = "S4 BCCT separated (7)",
             S5_noK = "S5 no K+ transport (4)")

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))
cores <- core_genes(unique(carriers$gene))
stopifnot(setequal(cores, bundles$gene))

cat("Carriage rate of each core family across classifiable genera:\n")
print(as.data.frame(carriers %>% filter(classifiable, gene %in% cores) %>%
    group_by(gene) %>% summarise(pct_genera = round(100 * mean(carrier), 1), .groups = "drop") %>%
    arrange(desc(pct_genera))))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: HOW EACH SCORES THE GENERA
# ══════════════════════════════════════════════════════════════════════════════

score_under <- function(scheme) {
    carriers %>%
        filter(classifiable, gene %in% cores) %>%
        left_join(bundles %>% select(gene, grp = all_of(scheme)), by = "gene") %>%
        group_by(taxon) %>%
        summarise(score = n_distinct(grp[carrier & !is.na(grp)]), .groups = "drop") %>%
        mutate(gen_norm = norm_genus(taxon)) %>%
        group_by(gen_norm) %>%
        summarise(score = max(score), .groups = "drop") %>%
        mutate(scheme = unname(schemes[scheme]))
}

all_scores <- map_dfr(names(schemes), score_under)
write.csv2(all_scores, file.path(out_dir, "genus_scores_by_scheme.csv"), row.names = FALSE)

cat("\n=== score distribution under each grouping ===\n")
print(as.data.frame(all_scores %>% count(scheme, score) %>%
    pivot_wider(names_from = score, values_from = n, values_fill = 0)))

# what the BCCT split actually buys: genera whose only betaine route is BCCT
bcct_only <- carriers %>%
    filter(classifiable, gene %in% c("betL", "opuAA", "opuAB", "proX")) %>%
    select(taxon, gene, carrier) %>%
    pivot_wider(names_from = gene, values_from = carrier) %>%
    filter(betL, !(opuAA | opuAB | proX))
write.csv2(bcct_only, file.path(out_dir, "bcct_only_genera.csv"), row.names = FALSE)
cat(sprintf("\nGenera whose ONLY betaine route is the BCCT family: %d of %d\n",
            nrow(bcct_only), n_distinct(carriers$taxon[carriers$classifiable])))
print(as.data.frame(bcct_only %>% select(taxon)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: DOES THE PRIMARY TEST CHANGE?
# ══════════════════════════════════════════════════════════════════════════════

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>%
    filter(timepoint == "baseline") %>%
    mutate(MAP = (SBP + 2 * DBP) / 3)

keep <- intersect(clin$sampleID, rownames(abund))
ab <- abund[keep, , drop = FALSE]
df <- clin %>% filter(sampleID %in% keep)
pseudo <- min(ab[ab > 0], na.rm = TRUE) / 2

sp_map <- tibble(mp_species = colnames(ab)) %>%
    left_join(taxtab %>% transmute(mp_species = Species, mp_genus = Genus), by = "mp_species") %>%
    mutate(gen_norm = norm_genus(mp_genus),
           prevalence = colMeans(ab > 0, na.rm = TRUE)[mp_species]) %>%
    filter(prevalence >= detect_thr)

# "resistant" = at or above the median non-zero score under that scheme, so each
# grouping is cut at a comparable place on its own scale
primary <- map_dfr(unname(schemes), function(sch) {
    sc <- all_scores %>% filter(scheme == sch)
    nz <- sc$score[sc$score > 0]
    cut <- if (!length(nz)) 1 else max(1, ceiling(median(nz)))
    if (cut < max(sc$score) && sum(sc$score >= cut) > 0.5 * nrow(sc)) cut <- cut + 1
    cut <- min(cut, max(sc$score))
    sel <- sc$gen_norm[sc$score >= cut]
    cols <- sp_map$mp_species[sp_map$gen_norm %in% sel]
    if (length(cols) < 2) return(NULL)
    x <- log10(rowSums(ab[, cols, drop = FALSE], na.rm = TRUE) + pseudo)
    d <- df %>% mutate(load = x[sampleID])
    map_dfr(outcomes, function(o) {
        m <- lm(as.formula(paste(o, "~ load +", paste(covars, collapse = " + "))), data = d)
        cf <- coef(summary(m))["load", ]
        tibble(scheme = sch, cut = cut, outcome = o, n_genera = length(sel),
               n_species = length(cols), estimate = cf[1], se = cf[2], pval = cf[4],
               lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
    })
}) %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()

write.csv2(primary, file.path(out_dir, "primary_test_by_scheme.csv"), row.names = FALSE)
cat("\n=== the aggregate test under each grouping ===\n")
print(as.data.frame(primary %>%
    select(scheme, cut, outcome, n_genera, n_species, estimate, lo, hi, pval, qval)))

p <- primary %>%
    mutate(scheme = fct_rev(factor(scheme, levels = unname(schemes)))) %>%
    ggplot(aes(x = estimate, y = scheme, colour = pval < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.5) +
    geom_text(aes(label = sprintf("%d sp.", n_species), x = hi), hjust = -0.2,
              size = 2.3, colour = "grey35") +
    facet_wrap(~ outcome, scales = "free_x") +
    scale_colour_manual(values = c("FALSE" = "grey45", "TRUE" = "#E64B35"),
                        labels = c("FALSE" = "p >= 0.05", "TRUE" = "p < 0.05"), name = NULL) +
    labs(x = "mmHg per log10 relative abundance of the selected taxa", y = NULL,
         title = "Does bundling the panel into functional mechanisms change the answer?",
         subtitle = paste0("Aggregate abundance of taxa scoring at or above each scheme's cut, ",
                           "adjusted for age, sex and ethnicity.\nBundling redistributes a ",
                           "signal already concentrated in potassium transport.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "primary_by_scheme.pdf"), p, width = 11, height = 5)

cat("\nDone.\n")
