# Microbiome compositional plots — BEAM study (placebo group)
# Barbara Verhaar, bjh.verhaar@gmail.com
# Stacked bar plots at species, genus, and family level across three timepoints:
# V2 (baseline), V4 (4 weeks treatment), V5 (1 week washout)

library(tidyverse)
library(ggthemes)
library(ggsci)

# ── Color palette & theme ──────────────────────────────────────────────────────
cols <- colorRampPalette(pal_cosmic()(10))

theme_composition <- function(base_size = 14, base_family = "sans") {
    library(grid)
    theme_foundation(base_size = base_size, base_family = base_family) +
        theme(
            plot.title       = element_text(face = "bold", size = rel(1.0), hjust = 0.5),
            panel.background = element_rect(colour = NA),
            plot.background  = element_rect(colour = NA),
            panel.border     = element_rect(colour = NA),
            axis.title       = element_text(face = "bold", size = rel(1)),
            axis.title.y     = element_text(angle = 90, vjust = 2),
            axis.title.x     = element_text(vjust = -0.2),
            axis.text        = element_text(),
            axis.line        = element_line(colour = "black"),
            axis.ticks       = element_line(),
            panel.grid.major = element_line(colour = "#f0f0f0"),
            panel.grid.minor = element_blank(),
            legend.key       = element_rect(colour = NA),
            legend.position  = "right",
            legend.key.size  = unit(0.4, "cm"),
            legend.spacing   = unit(0, "cm"),
            legend.text      = element_text(size = rel(0.7)),
            plot.margin      = unit(c(10, 5, 5, 5), "mm"),
            strip.background = element_rect(colour = "#f0f0f0", fill = "#f0f0f0"),
            strip.text       = element_text(face = "bold")
        )
}

visit_labels <- c("V2" = "Baseline", "V4" = "Treatment (4w)", "V5" = "Washout (1w)")

# ── Placebo participant IDs ────────────────────────────────────────────────────
demo_wide <- readRDS("data/BEAM/demographics_BEAM.RDS") %>%
    filter(Treatment_group == "Placebo") %>%
    select(participant_id = ID, Treatment_group)

placebo_ids <- demo_wide$participant_id

# ── MetaPhlAn parser ───────────────────────────────────────────────────────────
parse_metaphlan <- function(mp_raw, level = c("species", "genus", "family")) {
    level  <- match.arg(level)
    prefix <- switch(level, species = "s__", genus = "g__", family = "f__")

    mp_raw %>%
        filter(grepl(paste0("\\|", prefix, "[^|]+$"), clade_name)) %>%
        mutate(Tax = sub(".*\\|", "", clade_name)) %>%
        select(-clade_name) %>%
        pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance") %>%
        mutate(
            participant_id = str_remove(sample_id, "_V[0-9]+$"),
            visit          = str_extract(sample_id, "V[0-9]+$")
        ) %>%
        filter(participant_id %in% placebo_ids,
               visit %in% c("V2", "V4", "V5")) %>%
        mutate(visit = factor(visit, levels = c("V2", "V4", "V5"),
                              labels = unname(visit_labels)))
}

# ── Compositional plot builder ─────────────────────────────────────────────────
# Mean relative abundance per visit timepoint across placebo participants.
# Top n_top taxa are shown individually; remainder collapsed to "Other".
make_comp_plot <- function(mp_long, title_suffix = "species", n_top = 20) {

    top_taxa <- mp_long %>%
        group_by(Tax) %>%
        summarise(Abundance = mean(Abundance), .groups = "drop") %>%
        arrange(-Abundance) %>%
        slice_head(n = n_top) %>%
        pull(Tax)

    mb_agg <- mp_long %>%
        mutate(Tax2 = if_else(Tax %in% top_taxa, Tax, "Other")) %>%
        group_by(Tax2, sample_id, visit) %>%
        summarise(Abundance = sum(Abundance), .groups = "drop") %>%
        group_by(Tax2, visit) %>%
        summarise(Abundance = mean(Abundance), .groups = "drop") %>%
        mutate(
            Tax2 = fct_reorder(Tax2, Abundance),
            Tax2 = fct_relevel(Tax2, "Other", after = 0L)
        )

    lev <- levels(mb_agg$Tax2)
    set.seed(77)

    ggplot(mb_agg, aes(x = visit, y = Abundance, fill = Tax2)) +
        geom_bar(stat = "identity", colour = "black", linewidth = 0.15) +
        scale_fill_manual(
            values = rev(c(sample(cols(length(lev) - 1)), "grey90")),
            labels = lev
        ) +
        guides(fill = guide_legend(ncol = 1)) +
        labs(
            y     = "Mean relative abundance (%)",
            x     = "",
            title = paste("Microbiota composition —", title_suffix, "level"),
            fill  = ""
        ) +
        scale_y_continuous(expand = c(0, 0)) +
        theme_composition()
}

dir.create("results/microbiome/compositionalplots_beam", recursive = TRUE,
           showWarnings = FALSE)

# ── Load MetaPhlAn ─────────────────────────────────────────────────────────────
mp_raw <- read_tsv("data/processed_data/metaphlan_beam.txt", show_col_types = FALSE)

# ── Species ────────────────────────────────────────────────────────────────────
mp_species_long <- parse_metaphlan(mp_raw, "species")
cat(sprintf("Species-level rows (placebo, V2/V4/V5): %d\n", nrow(mp_species_long)))

(comp_species <- make_comp_plot(mp_species_long, "species"))
ggsave("results/microbiome/compositionalplots_beam/speciescomp_by_visit.pdf",
       comp_species, width = 7, height = 7)

# ── Genus ──────────────────────────────────────────────────────────────────────
mp_genus_long <- parse_metaphlan(mp_raw, "genus")

(comp_genus <- make_comp_plot(mp_genus_long, "genus"))
ggsave("results/microbiome/compositionalplots_beam/genuscomp_by_visit.pdf",
       comp_genus, width = 7, height = 7)

# ── Family ─────────────────────────────────────────────────────────────────────
mp_family_long <- parse_metaphlan(mp_raw, "family")

(comp_family <- make_comp_plot(mp_family_long, "family"))
ggsave("results/microbiome/compositionalplots_beam/familycomp_by_visit.pdf",
       comp_family, width = 7, height = 7)

# ── Per-sample stacked bar (individual-level view) ─────────────────────────────
# Each bar = one participant × visit. Ordered by visit, then participant ID.
make_individual_plot <- function(mp_long, title_suffix = "species", n_top = 15) {

    top_taxa <- mp_long %>%
        group_by(Tax) %>%
        summarise(Abundance = mean(Abundance), .groups = "drop") %>%
        arrange(-Abundance) %>%
        slice_head(n = n_top) %>%
        pull(Tax)

    mb_ind <- mp_long %>%
        mutate(Tax2 = if_else(Tax %in% top_taxa, Tax, "Other")) %>%
        group_by(Tax2, sample_id, visit, participant_id) %>%
        summarise(Abundance = sum(Abundance), .groups = "drop") %>%
        mutate(
            Tax2       = fct_reorder(Tax2, Abundance),
            Tax2       = fct_relevel(Tax2, "Other", after = 0L),
            sample_lbl = paste0(str_remove(participant_id, "BEAM_"), "\n", visit)
        )

    lev <- levels(mb_ind$Tax2)
    set.seed(77)

    ggplot(mb_ind, aes(x = sample_id, y = Abundance, fill = Tax2)) +
        geom_bar(stat = "identity", colour = "black", linewidth = 0.1) +
        scale_fill_manual(
            values = rev(c(sample(cols(length(lev) - 1)), "grey90")),
            labels = lev
        ) +
        guides(fill = guide_legend(ncol = 1)) +
        scale_y_continuous(expand = c(0, 0)) +
        facet_wrap(~visit, scales = "free_x", nrow = 1) +
        labs(
            y     = "Relative abundance (%)",
            x     = "Participant",
            title = paste("Per-sample composition —", title_suffix, "level"),
            fill  = ""
        ) +
        theme_composition() +
        theme(axis.text.x = element_text(size = rel(0.5), angle = 45, hjust = 1))
}

(comp_species_ind <- make_individual_plot(mp_species_long, "species"))
ggsave("results/microbiome/compositionalplots_beam/speciescomp_individual.pdf",
       comp_species_ind, width = 14, height = 7)

(comp_genus_ind <- make_individual_plot(mp_genus_long, "genus"))
ggsave("results/microbiome/compositionalplots_beam/genuscomp_individual.pdf",
       comp_genus_ind, width = 14, height = 7)

message("Done. Plots written to results/microbiome/compositionalplots_beam/")
