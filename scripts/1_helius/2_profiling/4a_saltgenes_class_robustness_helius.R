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
#    kept separate from OpuC rather than merged, because OpuB and OpuC are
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

out_dir <- "results/1_helius/saltgenes_class_robustness"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_precision      <- 0.7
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
bp_outcomes <- c("SBP", "DBP", "MAP")

bench <- read_tsv("data/refdb_v8_method_summary.tsv", show_col_types = FALSE) %>%
    filter(method == "diamond")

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
    clin <- readRDS("data/HELIUS/clinicaldata_long.RDS") %>% filter(timepoint == tp_filter)

    genes_wide <- read_tsv("data/HELIUS/profile_gene_counts.tsv", show_col_types = FALSE) %>%
        pivot_longer(-gene, names_to = "sampleID", values_to = "value") %>%
        pivot_wider(names_from = gene, values_from = value)

    gim <- setdiff(names(genes_wide), "sampleID")
    low_prec <- bench %>% filter(family %in% gim, precision < min_precision) %>% pull(family)
    genes_wide <- genes_wide %>% select(-all_of(low_prec))
    gene_cols_all <- setdiff(names(genes_wide), "sampleID")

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
                      Age, Sex, EthnicityTot, AntiHT, Metformin, LLD, log_ent) %>%
            drop_na(x, y, Age, Sex, EthnicityTot)
        if (outcome %in% bp_outcomes) d <- d %>% filter(AntiHT == "No")
        rhs <- "x + Age + Sex + EthnicityTot"
        if (spec %in% c("drugs", "full")) { rhs <- paste(rhs, "+ Metformin + LLD"); d <- d %>% drop_na(Metformin, LLD) }
        if (spec %in% c("entero", "full")) { rhs <- paste(rhs, "+ log_ent"); d <- d %>% drop_na(log_ent) }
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
                spec = c("base", "drugs", "entero", "full")) %>%
        pmap_dfr(function(cl, outcome, spec) fit_cell(cl, outcome, spec))
}

res <- bind_rows(process_timepoint("baseline", "baseline"),
                 process_timepoint("follow-up", "follow-up")) %>%
    group_by(timepoint, outcome, spec) %>%
    mutate(qval = p.adjust(pval, method = "fdr")) %>%
    ungroup()

write.csv2(res, file.path(out_dir, "class_robustness_all.csv"), row.names = FALSE)

cat("\n=== nominal cells per specification ===\n")
print(as.data.frame(res %>% group_by(spec) %>%
    summarise(tests = n(), nominal = sum(pval < 0.05), fdr = sum(qval < 0.05),
              expected = round(0.05 * n(), 1), .groups = "drop")), row.names = FALSE)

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
print(as.data.frame(track %>%
    transmute(timepoint, class, outcome,
              base = sprintf("%+.3f (%.4f)", estimate_base, pval_base),
              drugs = sprintf("%+.3f (%.4f)", estimate_drugs, pval_drugs),
              entero = sprintf("%+.3f (%.4f)", estimate_entero, pval_entero),
              full = sprintf("%+.3f (%.4f)", estimate_full, pval_full))),
    row.names = FALSE)

cat(sprintf("\nbase-nominal cells surviving p<0.05 in the full model: %d / %d\n",
            sum(track$pval_full < 0.05, na.rm = TRUE), nrow(track)))
