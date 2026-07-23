# saltbeam_analyses

Analysis code for two studies investigating dietary sodium, blood pressure, and the gut
microbiome:

- **SALT-3** — a crossover feeding study comparing a low-sodium diet (LSD) and a
  high-sodium diet (HSD) within the same participants.
- **BEAM** — a placebo-controlled intervention study with visits at baseline (V2), after
  4 weeks of salt intervention (V4), and after a 1-week washout (V5).

Microbiome composition comes from shotgun metagenomic sequencing, profiled with MetaPhlAn
(taxonomy) and HUMAnN (functional pathways). Analyses include baseline characteristics
tables, blood pressure and urine/ECV (extracellular volume) analyses, differential
abundance (linear mixed models on CLR-transformed abundances), compositional plots,
beta-diversity ordination, pathway analysis, and a combined SALT-3 + BEAM meta-analysis.

## Repository structure

```
scripts/
  0_data_preparation/   Clean raw SALT-3 data, merge MetaPhlAn/HUMAnN tables, ENA submission prep
  1_beamstudy/           BEAM-specific analyses
  2_salt3study/           SALT-3-specific analyses
  3_saltbeam/              Combined SALT-3 + BEAM analyses
data/                    Raw and processed data (not tracked in git)
results/                 Tables and figures produced by the scripts (not tracked in git)
pixi.toml                Environment definition and task pipeline
```

`data/` and `results/` are git-ignored — populate `data/` locally before running the
pipeline (see script headers for expected file paths).

## Setup

This project uses [pixi](https://pixi.sh) to manage the R environment and dependencies.

```bash
pixi install
```

## Running the pipeline

Each analysis step is a pixi task; dependent data-prep steps run automatically.

```bash
pixi run <task>       # run a single step
pixi run beam-all      # full BEAM pipeline
pixi run salt3-all      # full SALT-3 pipeline
pixi run combined-all    # combined BEAM + SALT-3 analyses
pixi run all               # everything, end to end
```

List all tasks and their descriptions:

```bash
pixi task list
```

Key tasks:

| Task | Description |
|---|---|
| `prep-clean-salt3` | Clean and process raw SALT-3 study data |
| `prep-merge-data` | Merge MetaPhlAn/HUMAnN tables for BEAM and SALT-3 |
| `beam-tableone` | Baseline characteristics table — BEAM |
| `beam-lmm` | LMM differential abundance (CLR) — BEAM placebo group |
| `beam-composition` | Compositional stacked-bar plots — BEAM |
| `beam-ordination` | Beta-diversity ordination — BEAM |
| `beam-pathway` | HUMAnN pathway analysis — BEAM |
| `salt3-tableone` | Baseline characteristics table — SALT-3 |
| `salt3-bp` | Blood pressure analysis — SALT-3 |
| `salt3-urine-ecv` | Urine sodium / ECV analysis — SALT-3 |
| `salt3-lmm` | LMM differential abundance (CLR) — SALT-3 |
| `salt3-composition` | Compositional stacked-bar plots — SALT-3 |
| `salt3-ordination` | Beta-diversity ordination — SALT-3 |
| `salt3-pathway` | HUMAnN pathway analysis — SALT-3 |
| `combined-saltbeam` | Combined BEAM + SALT-3 microbiome analysis |
| `combined-bp-microbiome` | Blood pressure vs microbiome, combined cohorts |

`prep-ena-beam` and `prep-ena-salt` prepare ENA submission sheets and only work on the
HPC cluster (hardcoded paths).

## Author

Barbara Verhaar — bjh.verhaar@gmail.com
