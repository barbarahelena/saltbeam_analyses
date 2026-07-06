## Merge metaphlan and humann tables
## Merges batch1 and batch2, then splits into Salt (S*) and BEAM (BEAM_*) studies

library(tidyverse)

# ── Directories ───────────────────────────────────────────────────────────────
data_dir    <- "data/pipeline_output"
results_dir <- "data/processed_data"
dir.create(results_dir, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 1.  MetaPhlAn tables
# ══════════════════════════════════════════════════════════════════════════════

read_metaphlan <- function(path) {
  # Skip the first comment line (#mpa_...) but keep clade_name as row key
  read_tsv(path, comment = "#", col_types = cols(.default = "c")) |>
    rename(clade_name = 1)
}

mp_b1 <- read_metaphlan(file.path(data_dir, "combined_table_batch1.txt"))
mp_b2 <- read_metaphlan(file.path(data_dir, "combined_table.txt"))

# Full join on clade_name (fills missing taxa with NA → convert to 0)
mp_merged <- full_join(mp_b1, mp_b2, by = "clade_name") |>
  mutate(across(-clade_name, ~ replace_na(as.numeric(.x), 0)))

# Split by study
mp_salt <- mp_merged |>
  select(clade_name, matches("^S\\d"))        # S + digit

mp_beam <- mp_merged |>
  select(clade_name, starts_with("BEAM_"))

# Save
write_tsv(mp_merged, file.path(results_dir, "metaphlan_merged.txt"))
write_tsv(mp_salt,   file.path(results_dir, "metaphlan_salt.txt"))
write_tsv(mp_beam,   file.path(results_dir, "metaphlan_beam.txt"))

message("MetaPhlAn: ", ncol(mp_merged) - 1, " samples merged")
message("  Salt: ",    ncol(mp_salt)   - 1, " samples")
message("  BEAM: ",    ncol(mp_beam)   - 1, " samples")

# ══════════════════════════════════════════════════════════════════════════════
# 2.  HUMAnN pathway tables
# ══════════════════════════════════════════════════════════════════════════════

read_humann <- function(path) {
  read_tsv(path, col_types = cols(.default = "c")) |>
    rename(Pathway = 1) |>
    # Strip "_Abundance" suffix from column names
    rename_with(~ str_remove(.x, "_Abundance$"), -Pathway)
}

hu_b1 <- read_humann(file.path(data_dir, "pathway_abundance_cpm_unstratified_batch1.txt"))
hu_b2 <- read_humann(file.path(data_dir, "pathway_abundance_cpm_unstratified.txt"))

# Full join
hu_merged <- full_join(hu_b1, hu_b2, by = "Pathway") |>
  mutate(across(-Pathway, ~ replace_na(as.numeric(.x), 0)))

# Split by study
hu_salt <- hu_merged |>
  select(Pathway, matches("^S\\d"))

hu_beam <- hu_merged |>
  select(Pathway, starts_with("BEAM_"))

# Save
write_tsv(hu_merged, file.path(results_dir, "humann_merged.txt"))
write_tsv(hu_salt,   file.path(results_dir, "humann_salt.txt"))
write_tsv(hu_beam,   file.path(results_dir, "humann_beam.txt"))

message("HUMAnN: ", ncol(hu_merged) - 1, " samples merged")
message("  Salt: ", ncol(hu_salt)   - 1, " samples")
message("  BEAM: ", ncol(hu_beam)   - 1, " samples")

