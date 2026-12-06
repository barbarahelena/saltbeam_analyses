# HELIUS — does panel breadth track documented osmotolerance, species by species?
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# 9_osmo_score_residual.R benchmarked the genus scores against a list of
# "known osmotolerant" genera that was asserted, not sourced. This script redoes
# it at species level with the evidence written down and graded.
#
# The honest finding is that the benchmark barely exists. Usable evidence means
# a MEASURED growth limit in NaCl for that species. On that standard:
#
#  - the tolerant side is real but narrow: E. coli (osmoregulation characterised
#    directly), other Enterobacteriaceae, and food-fermentation organisms whose
#    salt limits are published;
#  - the sensitive side is almost empty. No NaCl growth data was found for
#    Bacteroides, Faecalibacterium, Akkermansia, Prevotella or Bifidobacterium —
#    the taxa that dominate the gut are the ones nobody has measured.
#
# In vivo abundance shifts under a high-salt diet are deliberately NOT used as
# evidence of intrinsic salt sensitivity. A taxon can fall in a salt-fed gut
# through immune, competitive or mucosal routes without being osmotically
# impaired, so those studies cannot label an organism's physiology.
#
# Labels are graded and the AUC reported per tier, so a reader can see which
# part of any claim rests on measurement:
#   A  measured NaCl growth limit, or directly characterised osmoregulation
#   B  strong inference from a documented niche (brine fermentation, diagnostics)
#   C  assumed from physiology, no published NaCl data found
#
# Tier C is assumption, not benchmark, and is excluded from the headline.
#
# Section 1: Species breadth scores
# Section 2: The graded evidence table
# Section 3: Does breadth separate them?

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

assembly_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
out_dir      <- "results/1_helius/3_osmorich/osmotolerance_species_check"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SPECIES BREADTH SCORES
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_species.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.)))) %>%
    left_join(gene_class_map %>% select(gene, class), by = "gene")
cores <- core_genes(unique(carriers$gene))

sp <- carriers %>%
    filter(classifiable, gene %in% cores) %>%
    group_by(taxon, genus) %>%
    summarise(n_bins = first(n_bins),
              breadth = n_distinct(class[carrier]),
              count = sum(carrier), .groups = "drop")
cat(sprintf("Species with scores: %d | breadth range %d-%d\n",
            nrow(sp), min(sp$breadth), max(sp$breadth)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: THE GRADED EVIDENCE TABLE
# ══════════════════════════════════════════════════════════════════════════════

# `pattern` is matched against the GTDB species name in the catalogue.
# `pattern` is matched against the GTDB species name. Labels are per SPECIES,
# not per genus: salt tolerance varies within the lactobacilli, and treating
# them as one phenotype was what produced a spuriously perfect AUC in the first
# version of this check.
# `pattern` is matched against the GTDB species name. Labels are per SPECIES,
# not per genus: salt tolerance varies within the lactobacilli, so treating them
# as one phenotype produced a spuriously perfect AUC in an earlier version.
evidence <- tribble(
    ~pattern,                          ~phenotype,  ~tier, ~context,        ~basis,
    "^Escherichia coli",               "tolerant",  "A",   "lab",           "osmoregulation characterised directly (ProU/ProP betaine uptake, Kdp/Trk K+ transport)",
    "^Lactiplantibacillus plantarum",  "tolerant",  "A",   "food",          "measured growth at 5-10% NaCl across strains; one soy isolate to 18%",
    "^Enterococcus faecalis",          "tolerant",  "A",   "diagnostic",    "measured growth in 6.5% NaCl; standard identification criterion",
    "^Lactococcus lactis",             "tolerant",  "A",   "lab",           "OpuA/BusA betaine uptake characterised directly as an osmoregulatory system",
    "^Klebsiella pneumoniae",          "tolerant",  "B",   "clinical",      "Enterobacteriaceae; same osmoregulatory machinery as E. coli, limit not measured here",
    "^Citrobacter freundii",           "tolerant",  "B",   "clinical",      "Enterobacteriaceae; same machinery, limit not measured here",
    "^Leuconostoc mesenteroides",      "tolerant",  "B",   "food",          "initiates brined vegetable fermentation; niche inference, no limit found",
    "^Lactobacillus delbrueckii",      "sensitive", "B",   "dairy",         "dairy starter, low-salt niche; niche inference, no limit found",
    "^Lactobacillus acidophilus",      "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Lactobacillus amylovorus",       "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Lactobacillus paragasseri",      "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Ligilactobacillus ",             "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Limosilactobacillus ",           "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Faecalibacterium ",              "sensitive", "C",   "gut",           "ASSUMED: strict anaerobe, no measured NaCl limit found",
    "^Akkermansia muciniphila",        "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Prevotella copri",               "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Bacteroides uniformis",          "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Bifidobacterium ",               "sensitive", "C",   "gut",           "ASSUMED: no measured NaCl limit found",
    "^Streptococcus thermophilus",     "sensitive", "C",   "dairy",         "ASSUMED: dairy starter; no measured NaCl limit found"
)

labelled <- sp %>%
    mutate(row = row_number()) %>%
    cross_join(evidence) %>%
    filter(str_detect(taxon, pattern)) %>%
    group_by(row) %>% slice(1) %>% ungroup() %>%
    select(taxon, genus, n_bins, breadth, count, phenotype, tier, context, basis)

write.csv2(labelled, file.path(out_dir, "species_evidence_table.csv"), row.names = FALSE)
cat(sprintf("\nLabelled species matched in the catalogue: %d\n", nrow(labelled)))
print(as.data.frame(labelled %>% count(tier, phenotype, name = "n_species")))

cat("\n=== the species, by tier ===\n")
print(as.data.frame(labelled %>% arrange(tier, desc(breadth)) %>%
                        select(tier, phenotype, taxon, n_bins, breadth, count)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: DOES BREADTH SEPARATE THEM?
# ══════════════════════════════════════════════════════════════════════════════

auc_of <- function(d, score) {
    tol <- d[[score]][d$phenotype == "tolerant"]
    sen <- d[[score]][d$phenotype == "sensitive"]
    if (!length(tol) || !length(sen)) return(NA_real_)
    mean(outer(tol, sen, ">") + 0.5 * outer(tol, sen, "=="))
}

sets <- list(
    "Tier A only (gut-relevant evidence)"   = labelled %>% filter(tier == "A"),
    "Tiers A+B (evidence-based)"            = labelled %>% filter(tier %in% c("A", "B")),
    "All tiers incl. assumed (A+B+C)"       = labelled
)

res <- imap_dfr(sets, function(d, nm) {
    tibble(set = nm, n_tolerant = sum(d$phenotype == "tolerant"),
           n_sensitive = sum(d$phenotype == "sensitive"),
           auc_breadth = auc_of(d, "breadth"), auc_count = auc_of(d, "count"),
           p_breadth = tryCatch(wilcox.test(breadth ~ phenotype, data = d)$p.value,
                                error = function(e) NA_real_))
})
write.csv2(res, file.path(out_dir, "breadth_vs_osmotolerance.csv"), row.names = FALSE)
cat("\n=== does breadth rank documented-tolerant species above sensitive ones? ===\n")
print(as.data.frame(res))

# The sharpest test: within the lactic acid bacteria, where tolerance genuinely
# varies between species, does breadth track it?
lab_only <- labelled %>%
    filter(str_detect(genus, "Lactobacillus|Ligilactobacillus|Limosilactobacillus|Lactiplantibacillus|Lacticaseibacillus|Leuconostoc|Lactococcus"))
if (n_distinct(lab_only$phenotype) == 2) {
    cat("\n=== within the lactic acid bacteria only ===\n")
    cat(sprintf("  n tolerant %d, n sensitive %d | breadth AUC %.3f\n",
                sum(lab_only$phenotype == "tolerant"), sum(lab_only$phenotype == "sensitive"),
                auc_of(lab_only, "breadth")))
    print(as.data.frame(lab_only %>% arrange(desc(breadth)) %>%
                            select(phenotype, taxon, breadth, count)))
    write.csv2(lab_only, file.path(out_dir, "within_lab_check.csv"), row.names = FALSE)
}

cat("\nMean breadth by phenotype and tier:\n")
print(as.data.frame(labelled %>% group_by(tier, phenotype) %>%
                        summarise(n = n(), mean_breadth = round(mean(breadth), 2),
                                  mean_count = round(mean(count), 2), .groups = "drop")))

p <- labelled %>%
    mutate(lab = fct_reorder(taxon, breadth),
           facet = paste0("Tier ", tier)) %>%
    ggplot(aes(x = breadth, y = lab, colour = phenotype)) +
    geom_segment(aes(x = 0, xend = breadth, yend = lab), linewidth = 0.4) +
    geom_point(aes(size = n_bins)) +
    facet_grid(facet ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(tolerant = "#E64B35", sensitive = "#4DBBD5"), name = NULL) +
    scale_size_continuous(range = c(1, 4), trans = "log10", name = "HQ bins") +
    scale_x_continuous(breaks = 0:6, limits = c(0, 6)) +
    labs(x = "Distinct osmoadaptation mechanisms carried (of 6)", y = NULL,
         title = "Panel breadth against documented osmotolerance, species by species",
         subtitle = paste0("Tier A = gut-relevant evidence, B = strong evidence from a ",
                           "non-gut context, C = assumed with no published data.\n",
                           "Tier C is an assumption and is excluded from the headline AUC.")) +
    theme_Publication() +
    theme(axis.text.y = element_text(size = rel(0.55)),
          plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "breadth_vs_osmotolerance.pdf"), p, width = 11, height = 9)

cat("\nDone.\n")
