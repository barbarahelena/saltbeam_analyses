# Combined SALT-3 + BEAM salt-gene analysis — multi-subunit system colocalization
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# merged_systems.tsv (bin x system) classifies each assembly (bin) for 9
# multi-gene osmoadaptation systems (ect, mrp, opuA/B/C, ktr, trk, ots,
# galE_murB_mazG): whether the mandatory subunits were found, whether they
# sit on the same contig ("colocalized" — operon-level evidence), and whether
# the assembly itself looks fragmented at that locus. The three flags collapse
# to exactly one of three states per bin x system:
#   present=TRUE                       -> "Complete (colocalized)"
#   fragmented_assembly_flag=TRUE      -> "Fragmented (subunits scattered)"
#   neither                            -> "Absent / partial"
# (present=TRUE always implies colocalized=TRUE and fragmented=FALSE, and
# colocalized is never TRUE without present — confirmed on both studies'
# data before relying on it here.)
#
# Section 1: System completeness by study
# Section 2: Subunit completeness among incomplete systems
# Section 3: System carriers by taxonomy (genus), classified bins only

library(tidyverse)
library(ggthemes)
library(ggsci)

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

out_dir <- "results/2_trials/combined/saltgenes_systems"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

status_levels <- c("Complete (colocalized)", "Fragmented (subunits scattered)", "Absent / partial")
status_colors <- c("Complete (colocalized)"          = "#08306B",
                    "Fragmented (subunits scattered)" = "#6BAED6",
                    "Absent / partial"                = "#F0F0F0")

# ══════════════════════════════════════════════════════════════════════════════
# DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════

read_systems <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        mutate(
            study                    = study_name,
            status = case_when(
                present                  ~ "Complete (colocalized)",
                fragmented_assembly_flag ~ "Fragmented (subunits scattered)",
                TRUE                     ~ "Absent / partial"
            ),
            status = factor(status, levels = status_levels)
        )
}

sys_salt <- read_systems("data/SALT/merged_systems.tsv", "SALT3")
sys_beam <- read_systems("data/BEAM/merged_systems.tsv", "BEAM")
df_sys   <- bind_rows(sys_salt, sys_beam)

n_bins_salt <- n_distinct(sys_salt$bin_id)
n_bins_beam <- n_distinct(sys_beam$bin_id)
system_list <- sort(unique(df_sys$system))
cat(sprintf("Assemblies: %d total  |  SALT3: %d  |  BEAM: %d  |  Systems: %s\n",
            n_bins_salt + n_bins_beam, n_bins_salt, n_bins_beam,
            paste(system_list, collapse = ", ")))

# ── GTDB-Tk taxonomy, tagged by study ──────────────────────────────────────────
tax_ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")

read_taxonomy <- function(path, study_name) {
    read_tsv(path, show_col_types = FALSE) %>%
        transmute(
            bin_id = str_remove(user_genome, "\\.fa$"),
            study  = study_name,
            classification
        ) %>%
        separate(classification, into = tax_ranks, sep = ";", fill = "right", remove = TRUE) %>%
        mutate(across(all_of(tax_ranks), ~ na_if(str_remove(.x, "^[a-z]__"), "")))
}

taxonomy <- bind_rows(
    read_taxonomy("data/SALT/gtdbtk_dastool_bins.bac120.summary.tsv", "SALT3"),
    read_taxonomy("data/BEAM/gtdbtk_summary.tsv", "BEAM")
)

df_sys <- df_sys %>% left_join(taxonomy, by = c("bin_id", "study"))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: SYSTEM COMPLETENESS BY STUDY
# ══════════════════════════════════════════════════════════════════════════════

status_by_study <- df_sys %>%
    count(system, study, status, name = "n") %>%
    group_by(system, study) %>%
    mutate(pct = n / sum(n)) %>%
    ungroup()

status_overall <- df_sys %>%
    count(system, status, name = "n") %>%
    group_by(system) %>%
    mutate(pct = n / sum(n), study = "Overall") %>%
    ungroup()

system_status <- bind_rows(status_by_study, status_overall)
write.csv2(system_status, file.path(out_dir, "system_completeness.csv"), row.names = FALSE)
cat("\nSaved system_completeness.csv\n")

system_order <- status_overall %>%
    filter(status == "Complete (colocalized)") %>%
    arrange(desc(pct)) %>%
    pull(system)
system_order <- union(system_order, system_list)  # keep any system with 0% complete

complete_systems <- status_overall %>%
    filter(status == "Complete (colocalized)") %>%
    pull(system)
never_complete <- setdiff(system_list, complete_systems)
cat(sprintf("Systems never found complete/colocalized in either study: %s\n",
            paste(never_complete, collapse = ", ")))

p_status <- status_by_study %>%
    mutate(system = factor(system, levels = system_order)) %>%
    ggplot(aes(x = system, y = pct, fill = status)) +
    geom_col(width = 0.7, alpha = 0.9) +
    facet_wrap(~ study) +
    scale_fill_manual(values = status_colors, name = "") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "", y = "Assemblies (%)", title = "Salt-gene system completeness by study") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "system_completeness.pdf"), p_status,
       width = 9, height = 5.5, device = cairo_pdf)
cat("Saved: system_completeness.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: SUBUNIT COMPLETENESS AMONG INCOMPLETE SYSTEMS
# ══════════════════════════════════════════════════════════════════════════════
# Restricted to bins with >=1 subunit detected but not classified "complete" —
# shows how close partial/fragmented hits are to a full system, per system.

subunit_incomplete <- df_sys %>%
    filter(!present, subunit_count > 0)

max_subunits <- df_sys %>%
    group_by(system) %>%
    summarise(max_subunit_count = max(subunit_count), .groups = "drop")

write.csv2(subunit_incomplete %>% select(bin_id, study, system, subunit_count, status),
           file.path(out_dir, "subunit_completeness_incomplete.csv"), row.names = FALSE)
cat("Saved subunit_completeness_incomplete.csv\n")

p_subunit <- subunit_incomplete %>%
    left_join(max_subunits, by = "system") %>%
    mutate(system = factor(system, levels = system_order)) %>%
    ggplot(aes(x = system, y = subunit_count, fill = status)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.8, width = 0.6,
                 position = position_dodge2(preserve = "single")) +
    geom_text(data = max_subunits %>% mutate(system = factor(system, levels = system_order)),
              aes(x = system, y = max_subunit_count + 0.4, label = paste0("max=", max_subunit_count)),
              inherit.aes = FALSE, size = 2.8) +
    scale_fill_manual(values = status_colors, name = "") +
    labs(x = "", y = "Subunits detected",
         title = "Subunit completeness among incomplete systems",
         subtitle = "Assemblies with >=1 subunit detected but system not classified complete") +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "subunit_completeness.pdf"), p_subunit,
       width = 9, height = 6, device = cairo_pdf)
cat("Saved: subunit_completeness.pdf\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: SYSTEM CARRIERS BY TAXONOMY (classified assemblies only)
# ══════════════════════════════════════════════════════════════════════════════

df_classified <- df_sys %>% filter(!is.na(genus) | !is.na(phylum))

system_by_genus <- df_classified %>%
    mutate(genus = coalesce(genus, paste0("Unclassified (", phylum, ")"))) %>%
    group_by(system, genus) %>%
    summarise(n_assemblies  = n(),
              pct_complete  = mean(status == "Complete (colocalized)"),
              .groups = "drop") %>%
    arrange(system, desc(pct_complete))

write.csv2(system_by_genus, file.path(out_dir, "system_by_genus.csv"), row.names = FALSE)
cat(sprintf("\nSaved system_by_genus.csv — %d system x genus pairs (classified assemblies only)\n",
            nrow(system_by_genus)))

# All genera that carry >=1 system complete — a hard top-N cap isn't needed
# here since so few genera ever reach "complete" (see never_complete above)
carrier_genera <- system_by_genus %>%
    filter(pct_complete > 0) %>%
    pull(genus) %>%
    unique()
cat(sprintf("Genera carrying >=1 complete system: %d / %d classified genera\n",
            length(carrier_genera), n_distinct(system_by_genus$genus)))

p_genus <- system_by_genus %>%
    filter(genus %in% carrier_genera) %>%
    mutate(system = factor(system, levels = system_order)) %>%
    ggplot(aes(x = system, y = genus, fill = pct_complete)) +
    geom_tile(colour = "white") +
    scale_y_discrete(limits = rev) +
    scale_fill_gradientn(colours = c("#F7FBFF", "#6BAED6", "#08306B"),
                         limits = c(0, 1), labels = scales::percent, name = "Complete") +
    guides(fill = guide_colorbar(barwidth = unit(6, "cm"), barheight = unit(0.5, "cm"),
                                 title.position = "top")) +
    labs(x = "", y = "",
         title = sprintf("Salt-gene system carriers by genus (n=%d, classified assemblies)",
                          length(carrier_genera))) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())

ggsave(file.path(out_dir, "system_by_genus.pdf"), p_genus,
       width = 7, height = 13, device = cairo_pdf)
cat("Saved: system_by_genus.pdf\n")

message("\nDone. All outputs written to ", out_dir, "/")
