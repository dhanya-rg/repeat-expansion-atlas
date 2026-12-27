# Repeat Expansion Atlas

A computational analysis of repeat expansion disorders — disease-causing tandem repeats such as the CAG repeat in Huntington's disease (*HTT*), CTG in myotonic dystrophy (*DMPK*), CGG in fragile X syndrome (*FMR1*), GAA in Friedreich's ataxia (*FXN*), and the GGGGCC hexanucleotide repeat in C9orf72-linked ALS/FTD — combining curated clinical repeat-count thresholds with computational secondary-structure propensity scoring, synthesized into a manuscript draft.

## What's here

- **`01_literature/`** — Source papers (STRchive database, DeJesus-Hernandez 2011, Ash 2013, Mangiarini 1996, Iacoangeli 2019, Ramesh 2026, and others) plus a structured reading log (`reading_log.csv`) tracking each paper's DOI, model system, key findings, and manuscript section.
- **`02_data/`** — Raw reference data (STRchive locus database) and processed outputs (per-locus repeat stability scores).
- **`03_scripts/`** — Analysis pipeline:
  - `generate_repeats.py` — builds synthetic repeat sequences across loci/motifs and repeat counts, scores GC content and G-quadruplex (G4Hunter-style) propensity
  - `score_g4.py`, `download_papers.py`, `auto_fetch_oa.py` — supporting scoring and open-access paper retrieval utilities
  - `plot_results.py` — generates summary figures from the processed scores
- **`04_figures/`** — Generated figures (G4 propensity across repeat lengths, GC content by locus).

Manuscript drafts are kept locally under `05_manuscript/` (not tracked in this repo — see `.gitignore`) while under active editing ahead of NHSJS submission.

## Pipeline

```
02_data/raw/STRchive-loci.json ─┐
                                 ├─> 03_scripts/generate_repeats.py ─> 02_data/processed/repeat_stability_scores.csv ─> 03_scripts/plot_results.py ─> 04_figures/*.png
01_literature/ (reading log) ───┘
```

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install pandas numpy matplotlib seaborn
```
