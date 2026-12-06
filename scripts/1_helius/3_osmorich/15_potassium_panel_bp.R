# HELIUS — potassium transport as the exposure, on its own
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Earlier scripts treated potassium transport as the least interesting part of
# the panel: trkA is carried by 75% of genera and ktrA by 50%, so as a marker of
# OSMOTIC adaptation it is close to universal and carries little information,
# and 14_mechanism_bundling.R drops it entirely in scheme S5.
#
# That reasoning does not transfer to blood pressure. Potassium is not a generic
# ion here — dietary K+ lowers blood pressure, the colon is a site of K+
# handling, and Trk/Ktr/Kdp are the bacterial K+ uptake systems. A taxon that
# takes up luminal K+ is doing something with direct cardiovascular relevance,
# whatever its osmotic significance. So K+ carriage is tested here as an
# exposure in its own right, not as a component of an osmoadaptation
# score.
#
# The systems are tested SEPARATELY and not pooled, because they are not
# interchangeable and because their carrier sets overlap almost entirely — most
# kdpA carriers also carry trkA, so testing "kdpA carriers" against everything
# else largely re-tests trkA. Two designs avoid that: mutually exclusive
# carriage patterns, and a model holding all three loads simultaneously.
#   kdpA  KdpFABC, high-affinity, ATP-driven, induced under K+ limitation
#   ktrA  KtrAB, moderate affinity, Na+-coupled in many bacteria, so it ties
#         K+ uptake to Na+ handling directly
#   trkA  TrkAH, low-affinity, constitutive
#
# HELIUS carries no potassium measurement of any kind — no dietary K+, no
# urinary or serum K+ — so intake cannot be adjusted for or tested as an
# interaction. That is the main limitation of everything below.
#
# The aggregate design of script 10 is used throughout: one exposure, one test
# per outcome, so this adds a handful of tests, not another scan.
#
# Section 1: Potassium carriage across genera
# Section 2: Aggregate K+ exposure vs BP
# Section 3: Dose-response and the individual systems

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
out_dir <- cohort_out("results/1_helius/3_osmorich/potassium_panel_bp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# The K+ families this script was written around are kdpA, ktrA and trkA. The
# omnipresent-gene filter (scripts/omnipresent_genes.R) removes ktrA and trkA
# from the carrier catalogue, so they are not available here at all.
#
# That filter and this script disagree on principle, and the disagreement is
# worth stating rather than resolving silently. The filter drops a family for
# being carried by most bins, on the ground that it cannot discriminate taxa.
# This script's premise is that near-universal K+ carriage is uninformative
# about OSMOTIC adaptation and still informative about blood pressure, since
# dietary K+ lowers BP whatever the family's osmotic meaning. The filter
# therefore removes the two exposures this script exists to test, for a reason
# the script's own header rejects.
#
# Resolved against what the catalogue actually holds, so the script runs and
# reports the gap instead of failing on a missing column.
k_genes_intended <- c("kdpA", "ktrA", "trkA")
detect_thr  <- 0.10
covars      <- c("Age", "Sex")
outcomes    <- c("MAP", "SBP", "DBP")

norm_genus <- function(x) str_to_lower(str_remove(str_remove(x, "_[A-Z]+$"), "^Candidatus "))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1: POTASSIUM CARRIAGE ACROSS GENERA
# ══════════════════════════════════════════════════════════════════════════════

carriers <- read.csv2(file.path(assembly_dir, "saltgene_carriers_genus.csv"),
                      stringsAsFactors = FALSE) %>%
    mutate(across(c(classifiable, carrier, housekeeping), ~ as.logical(as.character(.))),
           carriage = as.numeric(str_replace(as.character(carriage), ",", ".")))

k_genes <- intersect(k_genes_intended, unique(carriers$gene))
cat(sprintf("K+ families intended: %s\n", paste(k_genes_intended, collapse = ", ")))
cat(sprintf("K+ families available in the catalogue: %s\n",
            if (length(k_genes)) paste(k_genes, collapse = ", ") else "NONE"))
if (length(k_genes) < length(k_genes_intended)) {
    cat(sprintf("REMOVED by the omnipresent-gene filter: %s — the separate-systems\n",
                paste(setdiff(k_genes_intended, k_genes), collapse = ", ")))
    cat("design below covers only what is left; see this script's header.\n")
}
if (length(k_genes) == 0) {
    stop("No K+ families left in the carrier catalogue — this script has nothing to test")
}

k_wide <- carriers %>%
    filter(classifiable, gene %in% k_genes) %>%
    select(taxon, gene, carrier) %>%
    pivot_wider(names_from = gene, values_from = carrier) %>%
    mutate(k_count = rowSums(across(all_of(k_genes)), na.rm = TRUE),
           gen_norm = norm_genus(taxon))

cat("Potassium carriage across classifiable genera:\n")
print(as.data.frame(carriers %>% filter(classifiable, gene %in% k_genes) %>%
    group_by(gene) %>% summarise(pct_carrier = round(100 * mean(carrier), 1), .groups = "drop")))
cat("\nNumber of K+ systems per genus:\n"); print(table(k_wide$k_count))
cat(sprintf("\nCo-occurrence of the %d available systems:\n", length(k_genes)))
print(as.data.frame(k_wide %>% count(across(all_of(k_genes)), name = "n_genera") %>%
                        arrange(desc(n_genera))))

k_norm <- k_wide %>%
    group_by(gen_norm) %>%
    summarise(k_count = max(k_count),
              across(all_of(k_genes), ~ any(.x)), .groups = "drop")

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2: AGGREGATE K+ EXPOSURE VS BP
# ══════════════════════════════════════════════════════════════════════════════

abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
clin   <- helius_clinical() %>%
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
    filter(prevalence >= detect_thr) %>%
    left_join(k_norm, by = "gen_norm") %>%
    filter(!is.na(k_count))

cat(sprintf("\nSpecies tested: %d, from %d scored genera\n",
            nrow(sp_map), n_distinct(sp_map$gen_norm)))
print(as.data.frame(sp_map %>% count(k_count, name = "n_species")))

load_for <- function(cols) {
    if (length(cols) < 2) return(NULL)
    log10(rowSums(ab[, cols, drop = FALSE], na.rm = TRUE) + pseudo)
}

fit_load <- function(x, outcome, label, n_sp) {
    d <- df %>% mutate(load = x[sampleID])
    m <- lm(as.formula(paste(outcome, "~ load +", paste(covars, collapse = " + "))), data = d)
    cf <- coef(summary(m))["load", ]
    tibble(exposure = label, outcome = outcome, n = nobs(m), n_species = n_sp,
           estimate = cf[1], se = cf[2], pval = cf[4],
           lo = cf[1] - 1.96 * cf[2], hi = cf[1] + 1.96 * cf[2])
}

exposures <- list(
    "K+ carriers (>=1 system)" = sp_map$mp_species[sp_map$k_count >= 1],
    "K+ rich (>=2 systems)"    = sp_map$mp_species[sp_map$k_count >= 2],
    "no K+ transport"          = sp_map$mp_species[sp_map$k_count == 0]
)

main <- imap_dfr(exposures, function(cols, nm) {
    x <- load_for(cols); if (is.null(x)) return(NULL)
    map_dfr(outcomes, ~ fit_load(x, .x, nm, length(cols)))
}) %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()

write.csv2(main, file.path(out_dir, "potassium_load_bp.csv"), row.names = FALSE)
cat("\n=== aggregate potassium exposure vs BP ===\n")
print(as.data.frame(main %>% select(exposure, outcome, n_species, estimate, lo, hi, pval, qval)))

# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3: DOSE-RESPONSE AND THE INDIVIDUAL SYSTEMS
# ══════════════════════════════════════════════════════════════════════════════

dose <- map_dfr(0:3, function(k) {
    cols <- sp_map$mp_species[sp_map$k_count == k]
    x <- load_for(cols); if (is.null(x)) return(NULL)
    map_dfr(outcomes, ~ fit_load(x, .x, paste0("exactly ", k, " systems"), length(cols))) %>%
        mutate(k_count = k)
}) %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
write.csv2(dose, file.path(out_dir, "potassium_dose_bp.csv"), row.names = FALSE)
cat("\n=== by exact number of K+ systems carried ===\n")
print(as.data.frame(dose %>% select(k_count, outcome, n_species, estimate, lo, hi, pval, qval)))

# (a) Mutually exclusive carriage patterns. Each species belongs to exactly one
# group, so the exposures do not overlap and each pattern is its own contrast.
sp_map <- sp_map %>%
    mutate(pattern = pmap_chr(across(all_of(k_genes)), function(...) {
        flags <- c(...)
        hit <- k_genes[!is.na(flags) & flags]
        if (length(hit)) paste(hit, collapse = "+") else "none"
    }))

pat_n <- sp_map %>% count(pattern, name = "n_species") %>% arrange(desc(n_species))
cat("\n=== mutually exclusive carriage patterns ===\n"); print(as.data.frame(pat_n))

exclusive <- map_dfr(pat_n$pattern[pat_n$n_species >= 2], function(pt) {
    cols <- sp_map$mp_species[sp_map$pattern == pt]
    x <- load_for(cols); if (is.null(x)) return(NULL)
    map_dfr(outcomes, ~ fit_load(x, .x, pt, length(cols)))
}) %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
write.csv2(exclusive, file.path(out_dir, "potassium_exclusive_patterns_bp.csv"), row.names = FALSE)
cat("\n=== each exclusive pattern vs BP ===\n")
print(as.data.frame(exclusive %>% select(exposure, outcome, n_species, estimate, lo, hi, pval, qval)))

# (b) All three system loads in one model, so each coefficient is adjusted for
# the other two. Collinearity is reported, since the carrier sets overlap.
sys_loads <- map(set_names(k_genes), function(g) load_for(sp_map$mp_species[sp_map[[g]]]))
dd <- df
for (g in k_genes) dd[[paste0("load_", g)]] <- sys_loads[[g]][dd$sampleID]

cat("\n=== correlation between the three system loads ===\n")
print(round(cor(dd[paste0("load_", k_genes)], use = "pairwise"), 3))

mutual <- map_dfr(outcomes, function(o) {
    fm <- as.formula(paste(o, "~", paste(c(paste0("load_", k_genes), covars), collapse = " + ")))
    m <- lm(fm, data = dd)
    vifs <- tryCatch({
        X <- model.matrix(m)[, paste0("load_", k_genes), drop = FALSE]
        diag(solve(cor(X)))
    }, error = function(e) rep(NA_real_, length(k_genes)))
    cf <- coef(summary(m))
    map_dfr(k_genes, function(g) {
        r <- cf[paste0("load_", g), ]
        tibble(exposure = g, outcome = o, n = nobs(m),
               estimate = r[1], se = r[2], pval = r[4],
               lo = r[1] - 1.96 * r[2], hi = r[1] + 1.96 * r[2],
               vif = unname(vifs[match(g, k_genes)]))
    })
}) %>% group_by(outcome) %>% mutate(qval = p.adjust(pval, method = "BH")) %>% ungroup()
write.csv2(mutual, file.path(out_dir, "potassium_mutually_adjusted_bp.csv"), row.names = FALSE)
cat("\n=== all three loads in one model (mutually adjusted) ===\n")
print(as.data.frame(mutual %>% select(exposure, outcome, estimate, lo, hi, pval, qval, vif)))

per_system <- exclusive

plot_dat <- bind_rows(
    main %>% mutate(panel = "Aggregate"),
    exclusive %>% mutate(panel = "Exclusive pattern"),
    mutual %>% select(exposure, outcome, estimate, se, pval, lo, hi) %>%
        mutate(n_species = NA_integer_, panel = "Mutually adjusted"),
    dose %>% mutate(panel = "By dose")
) %>% mutate(exposure = fct_rev(factor(exposure, levels = unique(exposure))))

p <- ggplot(plot_dat, aes(x = estimate, y = exposure, colour = pval < 0.05)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.45) +
    geom_text(aes(label = if_else(is.na(n_species), "", sprintf("%d sp.", n_species)), x = hi),
              hjust = -0.2, size = 2.2, colour = "grey35") +
    facet_grid(panel ~ outcome, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c("FALSE" = "grey45", "TRUE" = "#E64B35"),
                        labels = c("FALSE" = "p >= 0.05", "TRUE" = "p < 0.05"), name = NULL) +
    labs(x = "mmHg per log10 relative abundance of the carrying taxa", y = NULL,
         title = "Bacterial potassium transport as a blood-pressure exposure",
         subtitle = paste0("Adjusted for age and sex. HELIUS holds no potassium ",
                           "measurement, dietary or biochemical,\nso intake cannot be ",
                           "adjusted for — these are carriage associations only.")) +
    theme_Publication() +
    theme(plot.subtitle = element_text(hjust = 0.5, size = rel(0.6)))
ggsave(file.path(out_dir, "potassium_panel_bp.pdf"), p, width = 11, height = 8)

cat("\nDone.\n")
