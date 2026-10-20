# Microbiome compositional plots — SALT-3
# Barbara Verhaar, bjh.verhaar@gmail.com
# Groups by screening (baseline) eGFR: <60 vs ≥60 ml/min/1.73m² (fixed per participant)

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

# ── Demographics ───────────────────────────────────────────────────────────────
# Screening eGFR — fixed baseline kidney-function group per participant
egfr_baseline <- readRDS("data/processed_data/SALT3_long_labs.rds") %>%
    filter(visit == "screening") %>%
    select(participant_id, eGFR)

demo <- readRDS("data/processed_data/SALT3_long_demographics.rds") %>%
  filter(visit %in% c("HSD", "LSD")) %>%
  left_join(egfr_baseline, by = "participant_id") %>%
  mutate(
    egfr_group = case_when(
      eGFR >= 60 ~ "≥60 ml/min",
      eGFR <  60 ~ "<60 ml/min"
    ) %>% factor(levels = c("≥60 ml/min", "<60 ml/min")),
    visit = factor(visit, levels = c("LSD", "HSD"),
                   labels = c("Low-salt diet", "High-salt diet"))
  )

# ── MetaPhlAn parser ───────────────────────────────────────────────────────────
# Filters to the desired taxonomic level by checking the last pipe-delimited
# segment, then returns a long-format tibble (sample_id, Tax, Abundance).
parse_metaphlan <- function(mp_raw, level = c("species", "genus", "family")) {
  level  <- match.arg(level)
  prefix <- switch(level, species = "s__", genus = "g__", family = "f__")

  mp_raw %>%
    filter(grepl(paste0("\\|", prefix, "[^|]+$"), clade_name)) %>%
    mutate(Tax = sub(".*\\|", "", clade_name)) %>%    # keep last segment only
    select(-clade_name) %>%
    pivot_longer(-Tax, names_to = "sample_id", values_to = "Abundance")
}

# ── Compositional plot builder ─────────────────────────────────────────────────
# x-axis  = diet (HSD / LSD)
# facet   = eGFR group (≥60 ml/min / <60 ml/min)
# Each bar shows mean relative abundance across samples in that group × diet.
make_comp_plot <- function(mp_long, demo, title_suffix = "species", n_top = 20) {

  top_taxa <- mp_long %>%
    group_by(Tax) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    arrange(-Abundance) %>%
    slice_head(n = n_top) %>%
    pull(Tax)

  mb3 <- mp_long %>%
    mutate(Tax2 = if_else(Tax %in% top_taxa, Tax, "Other")) %>%
    group_by(Tax2, sample_id) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    left_join(demo %>% select(sample_id, visit, egfr_group),
              by = "sample_id") %>%
    filter(!is.na(egfr_group)) %>%
    group_by(Tax2, visit, egfr_group) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop") %>%
    mutate(
      Tax2 = fct_reorder(Tax2, Abundance),
      Tax2 = fct_relevel(Tax2, "Other", after = 0L)
    )

  lev <- levels(mb3$Tax2)
  set.seed(77)

  mb3 %>%
    ggplot(aes(x = visit, y = Abundance, fill = Tax2)) +
    geom_bar(stat = "identity", colour = "black", linewidth = 0.15) +
    scale_fill_manual(
      values = rev(c(sample(cols(length(lev) - 1)), "grey90")),
      labels = lev
    ) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(
      y     = "Relative abundance (%)",
      x     = "Diet",
      title = paste("Microbiota composition —", title_suffix, "level"),
      fill  = ""
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    facet_grid(~egfr_group) +
    theme_composition()
}

dir.create("results/2_trials/salt3/compositionalplots", recursive = TRUE,
           showWarnings = FALSE)

# ── Load MetaPhlAn ─────────────────────────────────────────────────────────────
mp_raw <- read_tsv("data/processed_data/metaphlan_salt.txt",
                   show_col_types = FALSE)

# ── Species ────────────────────────────────────────────────────────────────────
mp_species_long <- parse_metaphlan(mp_raw, "species")

(comp_species <- make_comp_plot(mp_species_long, demo, "species"))
ggsave("results/2_trials/salt3/compositionalplots/speciescomp_egfrgroup.pdf",
       comp_species, width = 9, height = 7)

# ── Genus ──────────────────────────────────────────────────────────────────────
mp_genus_long <- parse_metaphlan(mp_raw, "genus")

(comp_genus <- make_comp_plot(mp_genus_long, demo, "genus"))
ggsave("results/2_trials/salt3/compositionalplots/genuscomp_egfrgroup.pdf",
       comp_genus, width = 9, height = 7)

# ── Family ─────────────────────────────────────────────────────────────────────
mp_family_long <- parse_metaphlan(mp_raw, "family")

(comp_family <- make_comp_plot(mp_family_long, demo, "family"))
ggsave("results/2_trials/salt3/compositionalplots/familycomp_egfrgroup.pdf",
       comp_family, width = 9, height = 7)

message("Done. Plots written to results/2_trials/salt3/compositionalplots/")
