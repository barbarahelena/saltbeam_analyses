# Robustness of the class-level associations — HELIUS
# Barbara Verhaar, bjh.verhaar@gmail.com
#
# Re-runs 4_saltgenes_class_helius_heatmap.R under four changes, to test
# whether its nominal cells are functional signals or a taxonomic/technical
# axis read several ways.
#
# 1. Class map corrected. opuBA/BB/BC move out of "Glycine betaine synthesis":
#    OpuB is an ABC importer, the choline-specific sibling of OpuC, so the old
#    class mixed two choline-oxidising enzymes (betA/betB) with three
#    transporter subunits. They now sit in "Glycine betaine uptake (OpuB)",
#    kept separate from OpuC and not merged, because OpuB and OpuC are
#    near-homologs that DIAMOND confuses most readily — merging them would
#    hide exactly the ambiguity worth seeing. galE leaves the panel entirely:
#    it is a Leloir epimerase and LPS precursor gene, not a stress gene, and
#    it is the negative control used in 8b, which it cannot be while also
#    sitting inside a tested class.
# 2. Metformin and lipid-lowering drugs added, at both visits. Metformin
#    raises Escherichia and other Enterobacteriaceae and largely determines
#    who here has a raised HbA1c, so the HbA1c and DM columns are not
#    interpretable without it.
# 3. Each class additionally adjusted for Enterobacteriaceae relative
#    abundance. Glutathione (gsh/gor), trehalose (otsA/otsB) and nhaA are all
#    largely Proteobacterial — most Firmicutes use bacillithiol, not
#    glutathione — so those classes may be a Gram-negative abundance readout.
# 4. Cross-visit concordance. A cell significant at one visit only is treated
#    as unreplicated; the two visits are near-independent measurements of the
#    same participants.
#
# Ectoine and Compatible-solute transport cannot appear: ectB and proP fail
# the DIAMOND precision filter (0.677, 0.573) and ectA/ectC fail detection
# (0.9%, 0.8% of samples). Their absence is the filters, not curation.

library(tidyverse)
library(ggthemes)
library(ggsci)

# Read-scale detector classification and the sample-ID crosswalk.
# See scripts/profile_detectors.R for the gate and why it is on
# attribution, not on per-read precision.
source("scripts/profile_detectors.R")

# Outcome panels and the per-panel FDR.
source("scripts/outcome_panels.R")

out_dir <- cohort_out("results/1_helius/2_profiling/saltgenes_class_robustness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_genes_detected <- 10
detect_thr         <- 0.10
exclude_genes      <- c("opuAC", "opuCC", "betA", "otsA_otsB_fused", "galE")

gene_class_map <- tribble(
    ~gene,             ~class,
    "betB",            "Glycine betaine synthesis",
    "opuBA",           "Glycine betaine uptake (OpuB)",
    "opuBB",           "Glycine betaine uptake (OpuB)",
    "opuBC",           "Glycine betaine uptake (OpuB)",
    "opuAA",           "Glycine betaine uptake (OpuA/C)",
    "opuAB",           "Glycine betaine uptake (OpuA/C)",
    "opuCA",           "Glycine betaine uptake (OpuA/C)",
    "opuCB",           "Glycine betaine uptake (OpuA/C)",
    "betL",            "Glycine betaine uptake (OpuA/C)",
    "proX",            "Glycine betaine uptake (OpuA/C)",
    "otsA",            "Trehalose",
    "otsB",            "Trehalose",
    "gshA",            "Glutathione",
    "gshB",            "Glutathione",
    "gshF",            "Glutathione",
    "gor",             "Glutathione",
    "ectA",            "Ectoine",
    "ectB",            "Ectoine",
    "ectC",            "Ectoine",
    "proP",            "Compatible-solute transport",
    "trkA",            "Potassium transport",
    "trkH",            "Potassium transport",
    "ktrA",            "Potassium transport",
    "ktrB",            "Potassium transport",
    "ktrD",            "Potassium transport",
    "kdpA",            "Potassium transport",
    "mrpA",            "Na+/H+ antiport",
    "mrpA_mrpB_fused", "Na+/H+ antiport",
    "mrpB",            "Na+/H+ antiport",
    "mrpC",            "Na+/H+ antiport",
    "mrpD",            "Na+/H+ antiport",
    "mrpE",            "Na+/H+ antiport",
    "mrpF",            "Na+/H+ antiport",
    "mrpG",            "Na+/H+ antiport",
    "nhaA",            "Na+/H+ antiport",
    "mscL",            "Mechanosensitive channels",
    "mscS",            "Mechanosensitive channels",
    "cspA",            "General stress",
    "mazG",            "General stress"
)

outcomes <- c("SBP", "DBP", "MAP", "BMI", "WHR", "HbA1c", "TC", "HDL", "LDL", "Trig",
              "HT_BPMed", "MetSyn", "DM")
binary_set  <- c("HT_BPMed", "MetSyn", "DM")
# In the nodm cohort the reported outcomes are the BP panel only: DM has no
# cases there, and HbA1c among people selected for not being diabetic is a
# restricted-range variable whose coefficient does not mean what the
# full-cohort one means. See scripts/helius_cohort.R.
outcomes   <- cohort_keep_outcomes(outcomes)
binary_set <- cohort_keep_outcomes(binary_set)

bp_outcomes <- c("SBP", "DBP", "MAP")

# The terms each specification adds on top of x + Age + Sex, named so a cohort
# with no metformin users can drop the specifications that carry it: in the
# nodm cohort Metformin has one level and those models cannot be fitted.
spec_terms <- list(
    base   = character(0),
    drugs  = c("Metformin", "LLD"),
    entero = "log_ent",
    full   = c("Metformin", "LLD", "log_ent")
)
spec_terms <- cohort_drop_drug_specs(spec_terms)
specs      <- names(spec_terms)

# ── Enterobacteriaceae relative abundance per sample ──────────────────────────
abund  <- readRDS("data/HELIUS/shotgun_abundance.RDS")
taxtab <- readRDS("data/HELIUS/shotgun_taxtable.RDS")
ent_species <- taxtab$Species[taxtab$Family == "Enterobacteriaceae"]
ent_cols <- which(colnames(abund) %in% ent_species)
ent_raw  <- rowSums(abund[, ent_cols, drop = FALSE], na.rm = TRUE)
ent_tab  <- tibble(sampleID = rownames(abund),
                   log_ent  = log10(ent_raw + min(ent_raw[ent_raw > 0], na.rm = TRUE) / 2))
cat(sprintf("Enterobacteriaceae: %d species, detected in %.1f%% of samples\n",
            length(ent_cols), 100 * mean(ent_raw > 0)))

# ── Per-visit class analysis ──────────────────────────────────────────────────
process_timepoint <- function(tp_filter, tp_label) {
    clin <- helius_clinical() %>% filter(timepoint == tp_filter)

    genes_wide <- read_profile_counts("HELIUS", long = FALSE)

    gim <- setdiff(names(genes_wide), "sampleID")
    gene_cols_all <- profile_gene_gate(gim)
    genes_wide <- genes_wide %>% select(all_of(c("sampleID", gene_cols_all)))

    df <- clin %>% inner_join(genes_wide, by = "sampleID") %>%
        inner_join(ent_tab, by = "sampleID") %>%
        mutate(MAP = (SBP + 2 * DBP) / 3)

    gm <- as.matrix(df[gene_cols_all]); gm[is.na(gm)] <- 0
    df <- df[rowSums(gm > 0) >= min_genes_detected, ]

    gprev <- colSums(as.matrix(df[gene_cols_all]) > 0, na.rm = TRUE) / nrow(df)
    gene_keep <- setdiff(names(gprev)[gprev >= detect_thr], exclude_genes)

    class_lookup <- gene_class_map %>% filter(gene %in% gene_keep)
    classes_present <- sort(unique(class_lookup$class))

    gene_mat <- as.matrix(df[gene_keep]); gene_mat[is.na(gene_mat)] <- 0
    class_mat <- sapply(classes_present, function(cl) {
        gs  <- class_lookup$gene[class_lookup$class == cl]
        raw <- if (length(gs) == 1) gene_mat[, gs] else rowSums(gene_mat[, gs, drop = FALSE])
        log10(raw + min(raw[raw > 0]) / 2)
    })
    colnames(class_mat) <- paste0("class_", classes_present)
    df <- bind_cols(df, as_tibble(class_mat))

    cat(sprintf("\n[%s] %d participants | %d genes | classes: %s\n", tp_label, nrow(df),
                length(gene_keep), paste(classes_present, collapse = ", ")))

    fit_cell <- function(cl, outcome, spec) {
        binary <- outcome %in% binary_set
        d <- df %>%
            transmute(x = .data[[paste0("class_", cl)]], y = .data[[outcome]],
                      Age, Sex, AntiHT, Metformin, LLD, log_ent) %>%
            drop_na(x, y, Age, Sex)
        if (outcome %in% bp_outcomes) d <- d %>% filter(AntiHT == "No")
        add <- spec_terms[[spec]]
        rhs <- paste(c("x + Age + Sex", add), collapse = " + ")
        if (length(add) > 0) d <- d %>% drop_na(all_of(add))
        if (nrow(d) < 20) return(NULL)
        if (binary && n_distinct(d$y) < 2) return(NULL)
        f <- as.formula(paste("y ~", rhs))
        fit <- tryCatch(if (binary) glm(f, data = d, family = binomial) else lm(f, data = d),
                        error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        ct <- summary(fit)$coefficients
        pc <- if (binary) "Pr(>|z|)" else "Pr(>|t|)"
        if (!"x" %in% rownames(ct)) return(NULL)
        tibble(timepoint = tp_label, class = cl, outcome = outcome, spec = spec,
               n = nrow(d), estimate = ct["x", "Estimate"], se = ct["x", "Std. Error"],
               pval = ct["x", pc])
    }

    expand_grid(cl = classes_present, outcome = outcomes,
                spec = specs) %>%
        pmap_dfr(function(cl, outcome, spec) fit_cell(cl, outcome, spec))
}

res <- bind_rows(process_timepoint("baseline", "baseline"),
                 process_timepoint("follow-up", "follow-up")) %>%
    add_outcome_panel() %>%
    panel_fdr(within = c("timepoint", "spec"))

write.csv2(res, file.path(out_dir, "class_robustness_all.csv"), row.names = FALSE)

cat("\n=== nominal cells per specification ===\n")
print(as.data.frame(res %>% group_by(spec) %>%
    summarise(tests = n(), nominal = sum(pval < 0.05), fdr = sum(qval < 0.05),
              expected = round(0.05 * n(), 1), .groups = "drop")), row.names = FALSE)

cat("\n=== FDR within each outcome panel, per visit and specification ===\n")
report_panel_fdr(res, within = c("timepoint", "spec"))

# ── Cross-visit concordance, base specification ───────────────────────────────
conc <- res %>% filter(spec == "base") %>%
    select(timepoint, class, outcome, estimate, pval) %>%
    pivot_wider(names_from = timepoint, values_from = c(estimate, pval)) %>%
    filter(!is.na(pval_baseline), !is.na(`pval_follow-up`)) %>%
    mutate(both_nominal = pval_baseline < 0.05 & `pval_follow-up` < 0.05,
           same_sign    = sign(estimate_baseline) == sign(`estimate_follow-up`),
           replicated   = both_nominal & same_sign)
write.csv2(conc, file.path(out_dir, "class_crossvisit_concordance.csv"), row.names = FALSE)
cat(sprintf("\n=== cross-visit concordance (base spec) ===\ncells testable at both visits: %d | nominal at both with same sign: %d\n",
            nrow(conc), sum(conc$replicated)))
print(as.data.frame(conc %>% filter(replicated) %>%
    select(class, outcome, estimate_baseline, pval_baseline, `estimate_follow-up`, `pval_follow-up`)),
    row.names = FALSE, digits = 3)

# ── What happens to each base-nominal cell under adjustment ───────────────────
base_hits <- res %>% filter(spec == "base", pval < 0.05) %>% select(timepoint, class, outcome)
track <- res %>% semi_join(base_hits, by = c("timepoint", "class", "outcome")) %>%
    select(timepoint, class, outcome, spec, estimate, pval) %>%
    pivot_wider(names_from = spec, values_from = c(estimate, pval)) %>%
    arrange(pval_base)
write.csv2(track, file.path(out_dir, "class_nominal_cells_tracked.csv"), row.names = FALSE)
cat("\n=== each base-nominal cell, p under each specification ===\n")
# One column per surviving specification: a cohort with no metformin users has
# no drugs or full model, so the columns follow `specs` instead of being named.
disp <- track %>% select(timepoint, class, outcome)
for (s in specs) {
    disp[[s]] <- sprintf("%+.3f (%.4f)",
                         track[[paste0("estimate_", s)]], track[[paste0("pval_", s)]])
}
print(as.data.frame(disp), row.names = FALSE)

most_adjusted <- tail(specs, 1)
cat(sprintf("\nbase-nominal cells surviving p<0.05 in the %s model: %d / %d\n",
            most_adjusted,
            sum(track[[paste0("pval_", most_adjusted)]] < 0.05, na.rm = TRUE), nrow(track)))
