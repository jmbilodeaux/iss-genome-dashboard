# ISS Genome Dashboard

Interactive analysis of bacterial genomes isolated from the International Space Station (ISS) compared to their closest Earth counterparts.

This project re-analyzes the supplementary data from [Alnajem et al. 2025 (PMC12275766)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12275766/) using pairwise delta analysis, severity-weighted impact scoring, and strain-level risk stratification to provide deeper insight into what is *specifically changing* between ISS and Earth bacterial genomes.

## Key Findings

- **ARG burden is *lower* in most ISS isolates** — *K. pneumoniae* −40%, *E. coli* −52%, *A. pittii* −44% — consistent with reduced antibiotic pressure in the closed ISS environment
- **Focal high-impact acquisitions** — *K. pneumoniae* F3-2P gained the entire yersiniabactin High Pathogenicity Island (11 loci), directly adaptive to the iron-limited ISS environment and clinically concerning
- **4 of 22 ISS strains classified as HIGH risk** based on severity-weighted gene acquisition profiles
- **Hygiene zones** (WHC, Node 3) carry the highest-risk strains by swab location

## Dashboard

The dashboard (`figures/dashboard.html`) is a self-contained, interactive 26-slide story built with Plotly. Open it in any browser — no server required.

### Slide sequence

| # | Slide | Description |
|---|-------|-------------|
| 1 | Study Overview | Genome size, GC%, species distribution |
| 2 | ANI | Whole-genome similarity for each ISS/Earth pair |
| 3 | Assembly Quality | N50 and contig count comparison |
| 4 | BUSCO Completeness | Core genome completeness scores |
| 5 | Gene Content | CDS, tRNA, rRNA counts |
| 6 | COG Categories | Functional gene category comparison |
| 7 | COG Radar | Full functional profile overlay |
| 8 | ISS-Specific Genes | Genes unique to ISS strains by species and COG |
| 9 | ARG Counts | Per-genome ARG burden + distribution + unique vs shared |
| 10 | ARG Heatmap | Top-50 ARG presence/absence |
| 11 | VF Counts | Per-genome VF burden + distribution + unique vs shared |
| 12 | VF Heatmap | Top-60 VF presence/absence |
| 13 | Risk Landscape | ARG vs VF scatter (shape=origin, color=species pair) |
| 14 | ARG Delta | Pairwise gain/loss heatmap, hierarchically clustered |
| 15 | ARG by Species | Section 3.4 dumbbell plot — Earth vs ISS means per species |
| 16 | VF Delta | Pairwise VF gain/loss heatmap |
| 17 | ARG Ranking | ISS enrichment diverging bar (all variable ARGs) |
| 18 | VF Ranking | ISS enrichment diverging bar (all variable VFs) |
| 19 | ARG Watchlist | Impact score scatter (severity × enrichment × breadth) |
| 20 | VF Watchlist | VF impact score scatter |
| 21 | Evolved vs Dangerous | Strain risk quadrant scatter |
| 22 | ISS Location × Risk | Risk score by swab location, functional zone ordered |
| 23 | DefenseFinder | *Pending genome download — see pipeline scripts* |
| 24 | Earth Pangenome | *Pending Panaroo run — see pipeline scripts* |
| 25 | Gene Reference | All 233 variable ARG+VF genes annotated |
| 26 | Risk Table | All 22 ISS strains ranked by composite risk score |

## Setup

```bash
# Install pixi (https://pixi.sh)
curl -fsSL https://pixi.sh/install.sh | bash

# Install dependencies and build dashboard
pixi install
pixi run python build_dashboard.py

# Open dashboard
open figures/dashboard.html
```

## Standalone Figures

Individual slide figures are exported to `figures/slides/` as self-contained HTML files (Plotly CDN) — suitable for presentations.

## Analysis Pipeline (proposed additions)

Three scripts in `analysis_pipeline/` set up the next planned analyses:

```bash
# 1. Download 22 Earth counterpart genomes from NCBI
bash analysis_pipeline/01_download_genomes.sh

# 2. Run DefenseFinder (CRISPR-Cas, RM systems, etc.)
bash analysis_pipeline/02_run_defensefinder.sh

# 3. Generate Earth pangenome with Panaroo
bash analysis_pipeline/03_run_pangenome.sh

# 4. Rebuild dashboard (DefenseFinder + pangenome slides will auto-populate)
pixi run python build_dashboard.py
```

## Publication

See `PUBLICATION_OUTLINE.md` for the full manuscript outline, figure list, and table list targeting *Microbiome* or *npj Microbiology*.

## Data

Raw supplementary tables (mmc2–mmc8) from Alnajem et al. 2025 are required to build the dashboard. Place them in a directory named `ScienceDirect_files_*/` one level above this repo (i.e., in `../`). The data directory is excluded from version control.

## Dependencies

| Package | Purpose |
|---------|---------|
| python 3.12 | Runtime |
| pandas | Data loading and manipulation |
| plotly | Interactive figures and dashboard |
| scipy | Hierarchical clustering |
| openpyxl | Excel file reading |
| python-docx | Word file reading |

Managed via `pixi.toml`.

## License

MIT
