# Publication Outline

## Title (proposed)

**"Pairwise genomic analysis of ISS microbiome isolates reveals net antibiotic resistance gene erosion with focal virulence island acquisition and location-stratified biosafety risk"**

*Alternative (shorter):*
**"Selective genomic adaptation in ISS bacteria: resistance erosion, targeted pathogenicity island gains, and defense system remodeling"**

---

## Journal Targets

| Tier | Journal | Format | Notes |
|------|---------|--------|-------|
| Primary | *Microbiome* | Research Article | Open access, high-impact, methods-forward |
| Alternate | *npj Microbiology* | Research Article | Broad readership, space biology friendly |
| Commentary | *The Lancet Microbe* | Correspondence | If focused as methodological critique of original |
| Commentary | *Microbiological Spectrum* | Brief Report | If emphasizing biosafety angle |

**Key novelty over the original paper (PMC12275766):**
The original paper reports static presence/absence and total counts. Our analysis adds:
(1) pairwise ISS−Earth delta matrices for every ARG and VF gene,
(2) severity-weighted impact scoring to prioritize clinically meaningful changes,
(3) strain-level risk stratification,
(4) location×risk correlation,
(5) DefenseFinder-based defense system evolution analysis *(proposed)*,
(6) Earth pangenome as reference repertoire *(proposed)*.

---

## Abstract (draft)

Microbial communities aboard the International Space Station (ISS) pose an understudied biosafety challenge: the closed, recirculating environment and long-duration crew exposure create conditions that could select for pathogen evolution. We performed a comprehensive re-analysis of 22 ISS bacterial genome pairs spanning 11 species, comparing each ISS isolate directly to its closest Earth counterpart via Average Nucleotide Identity (ANI)-matched pairwise comparison. Contrary to the original authors' emphasis on acquired traits, our analysis reveals that **antibiotic resistance gene (ARG) burden was substantially lower in most ISS isolates** (*K. pneumoniae* −40%, *E. coli* −52%, *A. pittii* −44%), suggesting environmental pressure for metabolic streamlining rather than resistance amplification. However, select acquisitions are disproportionately concerning: *K. pneumoniae* F3-2P gained the complete **yersiniabactin High Pathogenicity Island** (11 loci), a siderophore system strongly linked to invasive infection and well-suited to the iron-limited ISS environment. Severity-weighted impact scoring identified a "Space Watchlist" of 12 ARGs and 15 VFs warranting targeted surveillance. Strain-level risk stratification placed 4 of 22 ISS isolates in a high-risk tier based on gene acquisition profiles. [+ DefenseFinder and pangenome results when available.] These findings reframe the ISS microbiome risk narrative: the concern is not uniform resistance amplification, but rather a small number of focal, high-impact genomic events in otherwise streamlined genomes.

**Keywords:** ISS microbiome, antibiotic resistance, virulence factors, pairwise genome comparison, biosafety, yersiniabactin, pangenome, DefenseFinder

---

## Manuscript Structure

### 1. Introduction (~600 words)

- The ISS as a unique selective environment: microgravity, radiation, closed-loop air/water, long crew exposure
- Previous culture-based and metagenomic ISS microbiome studies; gaps in functional genomic analysis
- The original Alnajem et al. (2025) study: what it reported and what its analysis approach missed
- The case for pairwise delta analysis over static presence/absence heatmaps
- Our three main questions:
  1. What *specifically* changed between each ISS strain and its Earth counterpart?
  2. Which changes are clinically meaningful vs noise?
  3. Are there environmental (location) or phylogenetic patterns to these changes?

---

### 2. Methods (~800 words)

#### 2.1 Data sources
- Supplementary Tables S1b–S7 from Alnajem et al. 2025 (PMC12275766)
- 22 ISS isolates, 22 Earth counterparts, 11 species
- ANI thresholds and pair matching criteria (from S1b)

#### 2.2 Pairwise delta analysis
- For each ISS/Earth pair: binary presence/absence vectors from S6 (ARG) and S7 (VF)
- Delta = ISS − Earth ∈ {−1, 0, +1} per gene per pair
- ISS enrichment score: (gains − losses) / n_pairs; range (−1, +1)
- Cross-species breadth: number of distinct species showing a gain

#### 2.3 Impact scoring
- **Impact score** = severity × enrichment × (1 + breadth/max_breadth)
- Severity: resistance/virulence class-based (1–10 scale; Table S1 in this paper)
- Carbapenemase = 10; MRSA = 9; ESBL/AmpC = 8; fluoroquinolone = 7; aminoglycoside = 6 etc.
- VF severity: siderophore/iron = 10; toxin/protease = 9; immune evasion/capsule = 8; secretion = 8; adhesin = 7

#### 2.4 Strain risk assessment
- Per-strain composite risk score: sum of (severity × genes gained) across all ARG and VF categories
- Risk tier assignment: high (score > 20), medium (10–20), low (< 10)

#### 2.5 DefenseFinder analysis *(proposed)*
- Genomes downloaded from NCBI using GCA accession numbers (Table 1)
- DefenseFinder v1.3 run on all 44 genomes (22 ISS + 22 Earth)
- Defense systems classified by type (CRISPR-Cas, RM system, Thoeris, Zorya, Druantia, etc.)
- Delta matrix computed identically to ARG/VF analysis
- Hypothesis: ISS strains under phage pressure from ISS-endemic phages may show expanded CRISPR arrays

#### 2.6 Earth pangenome *(proposed)*
- Panaroo v1.3 run on all 22 Earth genome assemblies with `--clean-mode moderate`
- Core genome: genes present in ≥99% of Earth genomes
- Accessory genome: genes present in 15–99%
- Unique genome: genes present in <15%
- Pangenome provides reference "what Earth bacteria in this species set carry" context for ISS gene gains

#### 2.7 ISS-specific unknown gene analysis
- ISS-specific genes (Table S5a–k) with COG category R (general function) or S (unknown function): n = 69
- COG IDs used to query the COG database and NCBI CDD for domain information
- Remote homology prediction: HHpred against PDB, Pfam, and SCOP databases
- Structure prediction: AlphaFold3 for highest-priority ISS-specific R/S genes
- Hypothesis: COG R/S genes may represent ISS-diverged variants of recognizable families

#### 2.8 Code and reproducibility
- All analysis performed in Python 3.12 (pixi environment); interactive dashboard generated using Plotly
- Code available at: [GitHub repository - TBD]

---

### 3. Results

#### 3.1 Genome quality and cohort characteristics (~300 words)
- Assembly quality (N50, BUSCO completeness) confirms high-quality data for both ISS and Earth genomes
- ISS genomes assembled at chromosome level (higher N50) due to long-read sequencing
- All ANI pairs above 95% threshold (same-species classification); 2 pairs (E. cancerogenus, P. conspicua) below 95% — more phylogenetically divergent Earth references

> **Figure 1.** Study overview: (A) genome size vs GC% scatter plot, ISS vs Earth; (B) assembly N50 and BUSCO completeness comparison; (C) ANI score distribution for all 22 ISS/Earth pairs.

#### 3.2 Functional gene content by COG category (~300 words)
- ISS genomes show modest reduction in CDS count on average
- ISS-specific genes (n=585 across all species): dominant categories are Mobilome (X, 92 genes/16%), Defense (V, 57/10%), and transport/metabolism
- E. cancerogenus and P. conspicua carry the most ISS-specific genes (>100 each), suggesting the greatest genomic divergence from Earth references

> **Figure 2.** COG functional annotation: (A) mean gene count per COG category, ISS vs Earth; (B) ISS-specific gene distribution by species and COG category; (C) COG radar profile overlay.

#### 3.3 Net antibiotic resistance gene erosion in ISS genomes (~500 words)
- Total ARG burden: most species show substantially *fewer* ARGs in ISS isolates
  - *K. pneumoniae*: 43 → 26 (−40%); *E. coli*: 42 → 20 (−52%); *A. pittii*: 27 → 15 (−44%)
  - *K. aerogenes*: identical count AND composition (25 = 25) — no evolutionary pressure in either direction
  - *S. aureus*: ISS slightly higher (mean 13.8 vs 12.8); gained PC1, ANT(9)-Ia, ErmA
- Pairwise delta heatmap reveals the ARG gains are *sparse and species-specific*, not broad
- No ARG gene reaches ISS enrichment of ±1.0 (gained or lost in ALL pairs): highest enrichment scores are 0.09–0.18, indicating changes in 2–4 of 22 pairs
- **Interpretation:** ISS environment does not systematically favor ARG acquisition; instead, ARG loss is the dominant signal, consistent with reduced antibiotic exposure in the closed ISS environment

> **Figure 3.** ARG landscape: (A) dumbbell plot of mean ARG count per species (Earth vs ISS), annotated with ISS-specific gene gains; (B) ARG presence/absence heatmap (top-50 by prevalence); (C) distribution of ARG counts (histogram) and gene pool: ISS-unique vs Earth-unique vs shared.

> **Figure 4.** Pairwise ARG delta analysis: (A) delta heatmap (genes × pairs, hierarchically clustered); (B) ISS enrichment ranking plot (diverging bars, all changing ARGs); (C) ARG Space Watchlist scatter (severity × enrichment × breadth).

#### 3.4 Targeted virulence factor acquisitions despite net conservation (~500 words)
- Overall VF counts are broadly similar between ISS and Earth strains (most variation is between species, not between ISS/Earth of the same species)
- However, *K. pneumoniae* F3-2P gained the **entire yersiniabactin High Pathogenicity Island** (11 loci): ybtA/E/P/Q/S/T/U/X, irp1, irp2, fyuA/psn
  - Yersiniabactin: highest-affinity bacterial iron chelator; scavenges iron from host proteins, enabling survival in iron-limited environments
  - The ISS is low in free iron → this acquisition is directly adaptive to the ISS environment AND increases invasive infection potential
- pairwise VF delta analysis shows 149 variable VF genes across 22 pairs; the ybt cluster accounts for 11 of the highest-enrichment VFs
- *K. quasipneumoniae* IF3SW-P1 gained 20 VFs including T6SS components (tssA-M, hcp variants) — gained contact-dependent killing apparatus against competing microbes

> **Figure 5.** Pairwise VF delta analysis: (A) delta heatmap (149 variable genes × 22 pairs, clustered); (B) VF enrichment ranking plot; (C) VF Space Watchlist scatter.

#### 3.5 Strain risk stratification: identifying the most evolved and most dangerous isolates (~400 words)
- 4 of 22 ISS strains classified as HIGH risk: *K. quasipneumoniae* IF3SW-P1, *K. pneumoniae* F3-2P, and 2 *S. aureus* strains
- *K. quasipneumoniae* IF3SW-P1: most genomically diverged (highest total changes) AND highest risk score — best candidate for priority surveillance
- *E. coli* 2.4A_Space_75: most genomically diverged by total change count (−22 ARG, −78 VF) — extreme streamlining with very low risk score; "evolved but safe"
- Risk landscape (total changes vs severity-weighted gain score) separates strains into four quadrants

> **Figure 6.** Strain risk assessment: (A) evolved vs dangerous scatter plot (total changes vs composite risk score, all 22 ISS strains); (B) comprehensive risk table (all strains, ranked by composite score with notable gene acquisitions).

#### 3.6 Location-associated risk patterns on the ISS (~300 words)
- Risk scores are not uniformly distributed across ISS locations
- Hygiene zone (WHC, Node 3) strains show elevated risk burden — surfaces where biofilm and contamination accumulate despite regular cleaning
- Strains isolated from crew quarters and dining areas carry lower risk profiles
- Bubble size (total genomic changes) also varies by location, independent of risk

> **Figure 7.** ISS location × risk analysis: bubble plot of risk score by swab location, ordered by functional zone (hygiene → science → habitation → exercise); bubble size = total genomic changes; companion table of all strains by location.

#### 3.7 Defense system evolution (DefenseFinder) *(proposed — pending genome download)*
- Defense systems identified across all 44 genomes using DefenseFinder
- Pairwise delta analysis: which defense systems were gained or lost in ISS vs Earth counterparts?
- Hypothesis being tested: ISS strains may have acquired CRISPR-Cas systems or other phage defense mechanisms in response to ISS-endemic phage exposure, or lost them due to reduced phage pressure
- Expected result: given the mobilome-heavy ISS-specific gene set (92 mobilome genes — many are prophage remnants), we may see evidence of active phage-bacteria arms races on the ISS

> **Figure 8 (proposed).** DefenseFinder analysis: (A) defense system presence/absence heatmap across all 44 genomes; (B) pairwise delta heatmap (ISS vs Earth); (C) defense system type distribution by species.

#### 3.8 Earth pangenome as reference repertoire *(proposed — pending genome download)*
- Core genome of Earth isolates: how many genes are conserved across all Earth strains?
- Accessory genome: what is the "available" gene pool that ISS strains drew from or contributed to?
- ISS gene gains placed in pangenome context: are ybt genes in the accessory genome of the Earth collection (suggesting HGT from a related strain) or absent entirely (suggesting novel acquisition)?
- Species-level pangenomes (e.g., all *K. quasipneumoniae* Earth genomes) contextualize ISS-specific gene gains

> **Figure 9 (proposed).** Earth pangenome: (A) pangenome accumulation curve (core, accessory, unique as n genomes increases); (B) pie chart breakdown of core/accessory/unique gene proportions; (C) ISS gene acquisitions mapped onto Earth pangenome categories.

#### 3.9 ISS-specific genes of unknown function: candidates for novel adaptation (~400 words)
- 69 of 585 ISS-specific genes (11.8%) carry COG categories R ("general function prediction only") or S ("function unknown")
- These are found primarily in *E. cancerogenus* (25 genes), *P. conspicua* (12), and *E. ludwigii* (14) — the species with the most phylogenetically distant Earth references (ANI < 97%)
- Key candidates upon further investigation:
  - **OpgC** (COG4645) — outer membrane glucan transporter; found in *E. cancerogenus*, *E. ludwigii*, *E. bugandensis*; cross-species presence suggests selective advantage; involved in biofilm matrix production and osmoregulatory response under low-water-activity conditions (relevant to ISS surface desiccation)
  - **VOC metalloenzyme** (COG3324) — vicinal oxygen chelate superfamily; broad substrate range; may confer oxidative stress tolerance (ISS elevated radiation)
  - **YedE** (COG2391) — sulfur compound transmembrane transport; sulfur limitation may occur in the ISS closed environment
  - **GvpP** (COG4980) in *P. conspicua* — gas vesicle biosynthesis protein; presence in a non-gas-vacuolate species is unusual and may represent a remnant or repurposed buoyancy/sensing system
  - **RhsA** (COG3209) in *P. conspicua* — Rhs toxin delivery system; polymorphic toxin for bacterial competition via T6SS; may expand the competitive repertoire
  - **YjcR** (COG5484) — appears in 3 independent species (*E. cancerogenus*, *E. ludwigii*, *P. conspicua*): parallel acquisition of the same unknown-function gene across lineages is a strong signal of positive selection
- **Methodological path forward** (next steps, pinned for future work):
  - Download ISS genome assemblies (BioProject PRJNA559178 and associated BioSamples from Alnajem et al. 2025)
  - Extract protein sequences for R/S category ISS-specific genes
  - Run HHpred (remote homology), InterProScan (domain), and AlphaFold3 (structure) to predict functions
  - For genes where structure predicts known fold families: mutational analysis to understand divergence from canonical function

> **Figure 10.** ISS-specific unknown gene analysis: (A) table of all 69 R/S genes by species and COG ID, with domain prediction scores; (B) structural similarity network (AlphaFold Foldseek clusters) of ISS-specific R/S proteins; *(both pending sequence data analysis)*

---

### 4. Discussion (~1000 words)

**Key narrative arc:**

**Para 1 — The dominant signal is gene loss, not gain.**
The original paper's framing ("ISS microbes carry concerning resistance and virulence genes") is accurate but incomplete. When you subtract what the Earth counterpart already carries, the overwhelming pattern is ARG erosion — consistent with reduced antibiotic pressure in the ISS closed environment and with theoretical models of genome streamlining under relaxed selection. This has a reassuring biosafety implication: the ISS is not a resistance gene incubator at the whole-community level.

**Para 2 — But focal acquisitions matter disproportionately.**
The yersiniabactin HPI acquisition in *K. pneumoniae* is the most clinically significant finding. Yersiniabactin directly counters the iron-limited ISS environment (explaining its selective advantage) while simultaneously enhancing virulence in a human host (its iron-scavenging capacity outcompetes host iron-withholding immunity). This is a textbook example of an environmental adaptation that carries a dual biosafety cost — adaptation and pathogenicity are linked in the same genes.

**Para 3 — *S. aureus* as a special case.**
Six ISS *S. aureus* strains show modest but consistent gains: PC1 (penicillin resistance), ANT(9)-Ia (spectinomycin), ErmA (MLSB resistance). These are classic mobile resistance elements in *S. aureus* — their acquisition on the ISS implies active *S. aureus*-to-*S. aureus* gene transfer within the ISS, possibly via bacteriophage. The immune evasion genes (staphylokinase, SCIN, CHIPS) in some strains add to the concern for *S. aureus* as the key priority pathogen on the ISS.

**Para 4 — Location matters.**
The hygiene zone (WHC, Node 3 near WHC) shows elevated risk strain burden — these are exactly the surfaces where biofilm accumulation, moisture, and repeated human contact create ideal conditions for bacterial persistence and evolution. This supports targeted environmental intervention in hygiene areas. Conversely, science/work and habitation areas carry lower-risk profiles, suggesting that the ISS cleaning regimen is differentially effective.

**Para 5 — Defense systems and the phage dimension.**
[Pending DefenseFinder results] Defense systems represent the phage-bacteria arms race dimension of ISS evolution, which has been almost entirely overlooked. The 92 mobilome genes in ISS-specific gene sets suggest active phage integration and excision. Whether ISS strains have acquired new CRISPR spacers specific to ISS-resident phage lineages — an indicator of active, ongoing phage exposure — would be a critical finding.

**Para 6 — Unknown genes as a research priority.**
The 11.8% of ISS-specific genes with unknown function (COG R/S) in species with the most genomic divergence from their Earth references (E. cancerogenus, P. conspicua) warrant targeted investigation. The parallel acquisition of the same R/S genes (e.g., YjcR/COG5484) in three independent lineages is a particularly strong signal — convergent evolution of unknowns is hard to explain unless these genes carry a selective advantage. Structure-function prediction using AlphaFold is the fastest path to prioritizing which unknowns to pursue experimentally.

**Para 7 — Biosafety recommendations.**
Based on our risk stratification:
1. *K. quasipneumoniae* IF3SW-P1 and *K. pneumoniae* F3-2P should be prioritized for detailed phenotypic characterization and potential removal from the ISS
2. The yersiniabactin HPI should be monitored via PCR-based surveillance in any future ISS bacterial isolates
3. Enhanced sampling of hygiene zones with longitudinal genomic monitoring
4. Pangenome surveillance: defining the ISS "resistome trajectory" over time requires repeat sampling with pangenome analysis

---

### 5. Conclusion (~150 words)

Pairwise genomic analysis of ISS microbes reveals a more nuanced picture than previously reported: net ARG erosion dominates the genomic landscape, consistent with reduced environmental antibiotic pressure, while a small number of focal acquisitions — particularly the yersiniabactin High Pathogenicity Island in *K. pneumoniae* — represent disproportionate biosafety risks. Our severity-weighted impact scoring framework provides a generalizable tool for future ISS microbiome surveillance studies. [DefenseFinder + pangenome conclusions TBD.] The 69 ISS-specific genes of unknown function, particularly those acquired convergently across multiple species, represent the most compelling unexplained signal from this dataset and warrant targeted structural and experimental follow-up. We recommend a shift from descriptive ISS microbiome profiling toward targeted, risk-stratified genomic surveillance focused on the handful of genes and strains identified here.

---

## Figure List

| # | Figure | Source | Status |
|---|--------|--------|--------|
| Fig 1 | Genome quality: size/GC scatter + N50/BUSCO + ANI pairs | Dashboard: overview, assembly, busco, ani | Ready |
| Fig 2 | COG functional categories + ISS-specific genes by species | Dashboard: cog_bar, iss_genes | Ready |
| Fig 3 | ARG dumbbell (Earth vs ISS by species) + ARG count distribution + gene pool | Dashboard: section34, arg | Ready |
| Fig 4 | ARG delta heatmap + enrichment ranking + watchlist scatter | Dashboard: arg_delta, arg_ranking, arg_watchlist | Ready |
| Fig 5 | VF delta heatmap + enrichment ranking + watchlist scatter | Dashboard: vf_delta, vf_ranking, vf_watchlist | Ready |
| Fig 6 | Evolved vs dangerous scatter + risk table | Dashboard: evolved_dangerous, risk_table | Ready |
| Fig 7 | ISS location × risk bubble plot | Dashboard: location_risk | Ready |
| Fig 8 | DefenseFinder heatmap + delta | Dashboard: stub added | Pending genomes |
| Fig 9 | Earth pangenome accumulation curves | Dashboard: stub added | Pending genomes |
| Fig 10 | Unknown gene analysis table + structure network | — | Pending sequences |

**Supplementary Figures:**
| # | Figure |
|---|--------|
| Supp Fig 1 | Full ARG presence/absence heatmap (top-50) |
| Supp Fig 2 | Full VF presence/absence heatmap (top-60) |
| Supp Fig 3 | ARG vs VF risk landscape scatter (all genomes) |
| Supp Fig 4 | Gene function reference table (all 233 variable ARG+VF genes) |

---

## Table List

| # | Table | Content |
|---|-------|---------|
| Table 1 | Genome metadata | All 22 ISS strains + 22 Earth counterparts: species, GCA accession, ANI, location, risk tier |
| Table 2 | Severity scoring system | ARG and VF class definitions and severity weights (1–10) |
| Table 3 | Space Watchlist | Top ARGs and VFs by impact score: gene, class, severity, enrichment, breadth, notable species |
| Table 4 | Strain risk assessment | All 22 ISS strains: ARG gained/lost, VF gained/lost, risk score, risk tier, notable acquisitions |
| Supp Table 1 | All 233 variable gene annotations | Gene, type, class, severity, ISS enrichment, breadth, function description |
| Supp Table 2 | ISS-specific unknown genes | COG ID, gene name, species, COG description, predicted domains (HHpred) |

---

## Proposed Pipeline: Genome Download + DefenseFinder + Pangenome

*(Scripts provided in `analysis_pipeline/` directory)*

### Step 1: Download Earth genomes
```bash
# Uses NCBI datasets CLI
datasets download genome accession \
  GCA_038441175.1 GCA_031851455.1 GCA_043971365.1 \
  GCA_046272195.1 GCA_041110985.2 GCA_028743335.1 \
  GCA_026729635.4 GCA_029962225.1 GCA_041861045.1 \
  GCA_030286285.1 GCA_026684275.1 GCA_014189265.1 \
  GCA_027570015.1 GCA_002095315.1 GCA_001444345.1 \
  GCA_001594205.1 GCA_022226975.1 GCA_039636625.1 \
  GCA_009912455.1 GCA_002633765.1 GCA_029917045.1 \
  GCA_007814725.1 \
  --include genome --filename earth_genomes.zip
```

### Step 2: Run DefenseFinder
```bash
pixi add defense-finder  # or: pip install defense-finder
defense-finder run --fasta genomes/*.fna --out-dir defensefinder_results/
```

### Step 3: Run Panaroo (pangenome)
```bash
pixi add panaroo prokka
prokka --outdir prokka_out/ --prefix strain genomes/earth_*.fna
panaroo -i prokka_out/*/*.gff -o panaroo_out/ --clean-mode moderate
```

---

## Note on Unknown ISS-Specific Genes

The 69 ISS-specific genes with COG R/S annotation are **not truly "unknown"** in the sense that they have no structural precedent — they have COG IDs and therefore some structural/evolutionary grouping. What's unknown is their specific biochemical function. Key insights from the COG IDs:

- **OpgC (COG4645)**: Found in 3 species. Outer membrane glucan transporter. Osmotic stress regulator — directly relevant to water-activity changes on the ISS.
- **YjcR (COG5484)**: Found in 3 independent species (convergent!). No known function. Priority for AlphaFold + HHpred.
- **VOC (COG3324)**: Vicinal oxygen chelate metalloenzyme. Broad redox chemistry. May protect against ISS radiation-induced oxidative stress.
- **GvpP (COG4980)**: Gas vesicle protein in a non-gas-vacuolate organism. May be repurposed for buoyancy in microgravity liquid films, or represent a vestige of recent HGT.
- **RhsA (COG3209)**: Polymorphic toxin; T6SS-delivered competitor killing. Increases competitive fitness against other ISS bacteria.

The path forward (pinned, requires sequences):
1. Extract FASTA sequences for all R/S ISS-specific genes from genome downloads
2. Run HHpred → identifies remote structural homologs even at <20% sequence identity
3. Run AlphaFold3 → structure-based function prediction
4. For top candidates: synthesize gene and express in E. coli; screen for growth phenotypes under ISS-relevant stressors (iron limitation, osmotic stress, UV, desiccation)
