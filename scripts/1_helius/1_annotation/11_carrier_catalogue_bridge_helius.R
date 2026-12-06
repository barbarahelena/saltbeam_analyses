# HELIUS salt-gene analysis — bridging the carrier catalogue to MetaPhlAn SGBs
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# The carrier catalogue (10_carrier_catalogue_helius.R) is keyed on GTDB-Tk
# names from the assemblies, while the exposure it has to be joined to is
# MetaPhlAn SGB abundance (shotgun_taxtable_sgb.RDS). Those are two separate
# namespaces, so before the carrier-adjusted sensitivity model can be written
# we need to know what fraction of carrier calls actually survives the join,
# and at which rank.
#
# Writes the crosswalk the sensitivity model consumes, plus the match-rate
# diagnostics behind the choice of rank.
#
# Section 1: Name normalisation and match rates
# Section 2: Crosswalk output

library(tidyverse)

out_dir <- "results/1_helius/1_annotation/saltgenes_assembly_helius"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# GTDB appends suffixes to genus names where it splits a genus (Blautia_A), and
# assigns sp<digits> placeholders to lineages with no named species. MetaPhlAn
# species are Genus_epithet. Normalising both to lowercase genus_epithet is the
# most that name matching can do; anything beyond it needs ANI, not strings.
norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))
norm_species <- function(x) paste0(norm_genus(word(x, 1)), "_", str_to_lower(word(x, 2)))

carriers <- read.csv2(file.path(out_dir, "saltgene_carriers_species.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))))

sgb <- readRDS("data/HELIUS/shotgun_taxtable_sgb.RDS")

mp <- sgb %>%
    transmute(sgb = SGB,
              mp_species = Species,
              mp_genus = Genus,
              sp_norm = str_to_lower(Species),
              gen_norm = norm_genus(Genus))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: NAME NORMALISATION AND MATCH RATES
# ══════════════════════════════════════════════════════════════════════════════

gtdb_species <- carriers %>%
    distinct(taxon, genus, classifiable) %>%
    mutate(sp_norm     = norm_species(taxon),
           gen_norm    = norm_genus(genus),
           placeholder = str_detect(word(taxon, 2), "^sp[0-9]+$"),
           sp_match    = sp_norm %in% mp$sp_norm,
           gen_match   = gen_norm %in% mp$gen_norm)

cat(sprintf("GTDB catalogue species: %d (classifiable: %d)\n",
            nrow(gtdb_species), sum(gtdb_species$classifiable)))
cat(sprintf("  of which sp<digits> placeholders with no named equivalent: %d (%.1f%%)\n",
            sum(gtdb_species$placeholder), 100 * mean(gtdb_species$placeholder)))
cat(sprintf("MetaPhlAn SGBs: %d | distinct species: %d | distinct genera: %d\n",
            nrow(mp), n_distinct(mp$sp_norm), n_distinct(mp$gen_norm)))

match_rates <- bind_rows(
    gtdb_species %>% mutate(set = "all catalogue species"),
    gtdb_species %>% filter(classifiable) %>% mutate(set = "classifiable (>=2 HQ bins)")
) %>%
    group_by(set) %>%
    summarise(n_species        = n(),
              pct_placeholder  = 100 * mean(placeholder),
              pct_species_match = 100 * mean(sp_match),
              pct_species_match_named_only = 100 * mean(sp_match[!placeholder]),
              pct_genus_match  = 100 * mean(gen_match),
              pct_no_match     = 100 * mean(!sp_match & !gen_match),
              .groups = "drop")

write.csv2(match_rates, file.path(out_dir, "carrier_bridge_match_rates.csv"), row.names = FALSE)
cat("\nMatch rates by rank:\n")
print(as.data.frame(match_rates), digits = 3)

# What matters for the sensitivity model is not how many species match but how
# many CARRIER CALLS survive, since carrier calls are concentrated in the
# well-sampled species.
calls <- carriers %>%
    filter(classifiable, !housekeeping, carrier) %>%
    mutate(sp_norm  = norm_species(taxon),
           gen_norm = norm_genus(genus),
           sp_match = sp_norm %in% mp$sp_norm,
           gen_match = gen_norm %in% mp$gen_norm)

call_rates <- tibble(
    carrier_calls       = nrow(calls),
    pct_species_matched = 100 * mean(calls$sp_match),
    pct_genus_matched   = 100 * mean(calls$gen_match)
)
write.csv2(call_rates, file.path(out_dir, "carrier_bridge_call_coverage.csv"), row.names = FALSE)
cat(sprintf("\nCarrier calls: %d | species-matched %.1f%% | genus-matched %.1f%%\n",
            call_rates$carrier_calls, call_rates$pct_species_matched, call_rates$pct_genus_matched))
cat("=> the sensitivity model runs at GENUS rank; species matching recovers too little.\n")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: CROSSWALK OUTPUT
# ══════════════════════════════════════════════════════════════════════════════

# Genus-rank crosswalk: one row per (GTDB genus, SGB), so the sensitivity model
# can sum SGB abundance over the SGBs belonging to a carrier genus.
bridge_genus <- carriers %>%
    distinct(gtdb_genus = genus) %>%
    mutate(gen_norm = norm_genus(gtdb_genus)) %>%
    inner_join(mp %>% select(sgb, mp_genus, mp_species, gen_norm), by = "gen_norm",
               relationship = "many-to-many") %>%   # one genus spans many SGBs, by design
    arrange(gtdb_genus, sgb)

write.csv2(bridge_genus, file.path(out_dir, "carrier_bridge_genus_to_sgb.csv"), row.names = FALSE)
cat(sprintf("\nSaved carrier_bridge_genus_to_sgb.csv — %d GTDB genera mapped to %d SGBs\n",
            n_distinct(bridge_genus$gtdb_genus), n_distinct(bridge_genus$sgb)))

bridge_species <- carriers %>%
    distinct(gtdb_species = taxon) %>%
    mutate(sp_norm = norm_species(gtdb_species)) %>%
    inner_join(mp %>% select(sgb, mp_species, sp_norm), by = "sp_norm") %>%
    arrange(gtdb_species, sgb)

write.csv2(bridge_species, file.path(out_dir, "carrier_bridge_species_to_sgb.csv"), row.names = FALSE)
cat(sprintf("Saved carrier_bridge_species_to_sgb.csv — %d GTDB species mapped to %d SGBs (kept for reference)\n",
            n_distinct(bridge_species$gtdb_species), n_distinct(bridge_species$sgb)))
