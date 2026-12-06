# HELIUS — which genera carry many osmoadaptation genes
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Reads saltgene_carriers_genus.csv (10_carrier_catalogue_helius.R) and scores
# every classifiable genus by osmo-richness = the number of osmoadaptation gene
# families it is a carrier for. The two housekeeping families (galE, murB) are
# scored separately and used as a detection-depth control, not added to the score.
#
# Focal set rule: classifiable genus, osmo-richness in the top decile, and
# present in the MetaPhlAn namespace (carrier_bridge_genus_to_sgb.csv) so that
# 2_osmorich_genera_bp.R can actually test it.
#
# Writes the scores, the focal set, and the diagnostics that say whether the
# score is tracking biology or assembly depth.
#
# Section 1: Osmo-richness scores
# Section 2: Detection-depth and genome-size controls
# Section 3: Focal set and MetaPhlAn availability

library(tidyverse)
library(ggthemes)
library(ggsci)

source(file.path("scripts", "1_helius", "3_osmorich", "gene_panel.R"))
source("scripts/genome_size_controls.R")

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
out_dir      <- "results/1_helius/3_osmorich/osmorich_genera"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

top_quantile <- 0.90   # focal set = genera at or above this quantile of osmo-richness

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: OSMO-RICHNESS SCORES
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))

panel        <- report_panel(unique(carriers$gene))
n_osmo_panel <- length(panel$core)
n_hk_panel   <- 0L   # no family is a control; see scripts/genome_size_controls.R
cat(sprintf("Scoring on the CORE panel: %d families (no gene is a control; %d housekeeping)\n",
            n_osmo_panel, n_hk_panel))

scores <- carriers %>%
    filter(classifiable) %>%
    group_by(genus = taxon) %>%
    summarise(
        n_bins       = first(n_bins),
        family       = first(family),
        phylum       = first(phylum),
        osmo_rich      = sum(carrier & gene %in% panel$core),
        osmo_rich_full = sum(carrier & !housekeeping),
        hk_carrier     = sum(carrier & housekeeping),
        mean_carriage_osmo = mean(carriage[gene %in% panel$core], na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(osmo_frac = osmo_rich / n_osmo_panel,
           gen_norm  = norm_genus(genus)) %>%
    arrange(desc(osmo_rich))

cat(sprintf("Classifiable genera scored: %d\n", nrow(scores)))
cat(sprintf("Core vs full osmo-richness: r = %.3f; %d genera change rank decile\n",
            cor(scores$osmo_rich, scores$osmo_rich_full),
            sum(ntile(scores$osmo_rich, 10) != ntile(scores$osmo_rich_full, 10))))
cat(sprintf("Osmo-richness: median %d, IQR %d-%d, max %d\n",
            median(scores$osmo_rich),
            quantile(scores$osmo_rich, 0.25), quantile(scores$osmo_rich, 0.75),
            max(scores$osmo_rich)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: DETECTION-DEPTH AND HOUSEKEEPING CONTROLS
# ══════════════════════════════════════════════════════════════════════════════

# A genus can look rich simply because it has many well-assembled HQ bins, or
# because its genomes are large enough to carry more of anything. Two checks:
# osmo-richness against bin count, and against the genus's median
# completeness-corrected genome size. Neither should separate the focal set if
# the score is osmoadaptation-specific.
#
# The second check used to be housekeeping carriage. galE and murB are no
# longer treated as housekeeping — they are panel genes under the
# galE/murB/mazG osmoadaptation report — so genome size takes that role here,
# as it does throughout (scripts/genome_size_controls.R).
genus_gs <- read_bins_for_size() %>%
    filter(!is.na(gs_adj), nzchar(genus)) %>%
    group_by(genus) %>%
    summarise(gs_adj = median(gs_adj), .groups = "drop")

sc_gs   <- scores %>% left_join(genus_gs, by = "genus")
ct_bins <- cor.test(scores$osmo_rich, log10(scores$n_bins), method = "spearman")
ct_gs   <- cor.test(sc_gs$osmo_rich, sc_gs$gs_adj, method = "spearman")

controls <- tibble(
    check = c("osmo_rich vs log10(n_bins)", "osmo_rich vs genus genome size"),
    rho   = c(unname(ct_bins$estimate), unname(ct_gs$estimate)),
    pval  = c(ct_bins$p.value, ct_gs$p.value)
)
write.csv2(controls, file.path(out_dir, "osmorich_depth_controls.csv"), row.names = FALSE)
cat("\nDetection-depth controls:\n"); print(as.data.frame(controls))

p_depth <- ggplot(scores, aes(x = n_bins, y = osmo_rich)) +
    geom_point(aes(colour = phylum), alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.5) +
    scale_x_log10() +
    scale_colour_npg() +
    labs(x = "HQ bins per genus (log10)", y = "Osmoadaptation families carried",
         colour = NULL,
         title = "Osmo-richness against assembly depth",
         subtitle = sprintf("Spearman rho = %.2f, p = %.3g", ct_bins$estimate, ct_bins$p.value)) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_vs_bins.pdf"), p_depth, width = 7, height = 5.5)

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: FOCAL SET AND METAPHLAN AVAILABILITY
# ══════════════════════════════════════════════════════════════════════════════

bridge <- read.csv2(file.path(assembly_dir, "carrier_bridge_genus_to_sgb.csv"),
                    stringsAsFactors = FALSE)
mp_genera <- unique(bridge$gen_norm)

cut_rich <- as.numeric(quantile(scores$osmo_rich, top_quantile))
scores <- scores %>%
    mutate(in_metaphlan = gen_norm %in% mp_genera,
           osmo_rich_set = osmo_rich >= cut_rich,
           focal = osmo_rich_set & in_metaphlan)

cat(sprintf("\nTop-decile cutoff: osmo-richness >= %g\n", cut_rich))
cat(sprintf("Genera at or above cutoff: %d, of which in MetaPhlAn: %d\n",
            sum(scores$osmo_rich_set), sum(scores$focal)))
cat(sprintf("Enterobacteriaceae share of the focal set: %d / %d\n",
            sum(scores$family[scores$focal] == "Enterobacteriaceae"), sum(scores$focal)))

write.csv2(scores, file.path(out_dir, "osmorich_genus_scores.csv"), row.names = FALSE)
write.csv2(scores %>% filter(focal) %>% arrange(desc(osmo_rich)),
           file.path(out_dir, "osmorich_genus_set.csv"), row.names = FALSE)

cat("\nFocal set:\n")
print(as.data.frame(scores %>% filter(focal) %>%
                        select(genus, family, phylum, n_bins, osmo_rich, hk_carrier)))

# The osmo-poor comparison set that script 2 uses as a negative control: bottom
# tercile of the MetaPhlAn-available genera. The bottom decile of all genera is
# too thin to abundance-match, because MetaPhlAn coverage itself rises with
# osmo-richness (tabulated below).
mp_scores <- scores %>% filter(in_metaphlan)
cut_poor  <- as.numeric(quantile(mp_scores$osmo_rich, 1 / 3))
poor <- mp_scores %>% filter(osmo_rich <= cut_poor)
write.csv2(poor %>% arrange(osmo_rich),
           file.path(out_dir, "osmopoor_genus_set.csv"), row.names = FALSE)
cat(sprintf("\nOsmo-poor control set (osmo-richness <= %g, in MetaPhlAn): %d genera\n",
            cut_poor, nrow(poor)))

mp_coverage <- scores %>%
    group_by(osmo_rich) %>%
    summarise(n_genera = n(), n_in_metaphlan = sum(in_metaphlan),
              pct_in_metaphlan = 100 * mean(in_metaphlan), .groups = "drop")
write.csv2(mp_coverage, file.path(out_dir, "osmorich_metaphlan_coverage.csv"), row.names = FALSE)
cat("\nMetaPhlAn coverage by osmo-richness:\n"); print(as.data.frame(mp_coverage))

p_rank <- scores %>%
    slice_max(osmo_rich, n = 40) %>%
    mutate(genus = fct_reorder(genus, osmo_rich)) %>%
    ggplot(aes(x = osmo_rich, y = genus, fill = phylum)) +
    geom_col() +
    scale_fill_npg() +
    # The open points used to mark housekeeping families carried. With no
    # family flagged housekeeping that series was always zero, so the layer and
    # its caption are gone. The subtitle now carries the control that matters:
    # genome size, which this score is partly tracking.
    labs(x = "Osmoadaptation families carried", y = NULL, fill = NULL,
         title = "Top 40 genera by osmoadaptation gene carriage",
         subtitle = sprintf(paste0("%d families in the scored panel, across %d classifiable genera. ",
                                   "Carriage correlates with\ngenus genome size (Spearman %.2f, p = %.3g), ",
                                   "so a tall bar is partly a large genome."),
                            n_osmo_panel, nrow(scores),
                            unname(ct_gs$estimate), ct_gs$p.value)) +
    theme_Publication()
ggsave(file.path(out_dir, "osmorich_top_genera.pdf"), p_rank, width = 8, height = 10)

cat("\nDone.\n")
