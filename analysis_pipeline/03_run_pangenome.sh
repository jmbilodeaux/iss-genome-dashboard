#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# 03_run_pangenome.sh
# Generate a pangenome of the Earth counterpart genomes using Panaroo.
# Panaroo is preferred over Roary for genome quality robustness.
#
# Requires: prokka (for annotation), panaroo
#   pixi add prokka panaroo
#
# Usage: bash analysis_pipeline/03_run_pangenome.sh
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

GENOME_DIR="analysis_pipeline/genomes/earth"
PROKKA_DIR="analysis_pipeline/pangenome/prokka"
PANAROO_DIR="analysis_pipeline/pangenome/panaroo"
mkdir -p "$PROKKA_DIR" "$PANAROO_DIR"

# Species groupings from S1b (for per-species pangenomes)
declare -A SPECIES_ACCS=(
  ["S_aureus"]="GCA_001444345.1 GCA_001594205.1 GCA_022226975.1 GCA_039636625.1 GCA_009912455.1 GCA_002633765.1"
  ["K_quasipneumoniae"]="GCA_041861045.1 GCA_030286285.1 GCA_026684275.1 GCA_014189265.1"
  ["E_bugandensis"]="GCA_031851455.1 GCA_043971365.1"
)

# ── Step 1: Prokka annotation ─────────────────────────────────────────────────
echo "Annotating Earth genomes with Prokka..."
for fna in "$GENOME_DIR"/*.fna; do
  [ -f "$fna" ] || continue
  prefix=$(basename "$fna" .fna)
  outdir="$PROKKA_DIR/$prefix"
  if [ -d "$outdir" ]; then
    echo "  Skip: $prefix (done)"
    continue
  fi
  echo "  Prokka: $prefix"
  prokka --outdir "$outdir" --prefix "$prefix" \
         --kingdom Bacteria --norrna --notrna \
         "$fna" 2>/dev/null
done

# ── Step 2: Global Earth pangenome (all 22 genomes) ──────────────────────────
echo ""
echo "Running Panaroo — global Earth pangenome (all 22 genomes)..."
GFF_FILES=$(find "$PROKKA_DIR" -name "*.gff" | tr '\n' ' ')

panaroo \
  -i $GFF_FILES \
  -o "$PANAROO_DIR/global" \
  --clean-mode moderate \
  -t 8 \
  --remove-invalid-genes \
  2>&1 | tee "$PANAROO_DIR/global_panaroo.log"

echo "Global pangenome → $PANAROO_DIR/global/"

# ── Step 3: Per-species pangenomes for multi-strain species ──────────────────
echo ""
echo "Running per-species pangenomes..."
for sp in "${!SPECIES_ACCS[@]}"; do
  sp_gffs=""
  for acc in ${SPECIES_ACCS[$sp]}; do
    gff="$PROKKA_DIR/$acc/$acc.gff"
    [ -f "$gff" ] && sp_gffs="$sp_gffs $gff"
  done
  n=$(echo $sp_gffs | wc -w)
  if [ "$n" -lt 2 ]; then
    echo "  Skip $sp: need ≥2 genomes, found $n"
    continue
  fi
  echo "  Panaroo: $sp ($n genomes)"
  outdir="$PANAROO_DIR/$sp"
  mkdir -p "$outdir"
  panaroo -i $sp_gffs -o "$outdir" --clean-mode moderate -t 4 \
    2>&1 | tee "$outdir/panaroo.log"
done

# ── Step 4: Parse pangenome results ──────────────────────────────────────────
echo ""
echo "Parsing pangenome results..."
python3 - <<'PYEOF'
import pandas as pd, os

panaroo_dir = "analysis_pipeline/pangenome/panaroo/global"
summary_f = os.path.join(panaroo_dir, "gene_presence_absence.csv")

if not os.path.exists(summary_f):
    print(f"File not found: {summary_f}")
    print("Panaroo may not have completed. Check the log file.")
    exit(0)

pres_abs = pd.read_csv(summary_f)
n_genomes = pres_abs.shape[1] - 3  # subtract gene, annotation, avg_sequences cols
print(f"Total genomes in pangenome: {n_genomes}")
print(f"Total genes in pangenome:   {len(pres_abs)}")

# Classify
counts = pres_abs.iloc[:, 3:].notna().sum(axis=1)
core      = (counts >= n_genomes * 0.99).sum()
soft_core = ((counts >= n_genomes * 0.95) & (counts < n_genomes * 0.99)).sum()
shell     = ((counts >= n_genomes * 0.15) & (counts < n_genomes * 0.95)).sum()
cloud     = (counts < n_genomes * 0.15).sum()

print(f"\nPangenome breakdown:")
print(f"  Core (≥99%):       {core:5d} genes")
print(f"  Soft-core (95–99%): {soft_core:5d} genes")
print(f"  Shell (15–95%):    {shell:5d} genes")
print(f"  Cloud (<15%):      {cloud:5d} genes")
print(f"  TOTAL:             {len(pres_abs):5d} genes")

# Save summary
summary = pd.DataFrame({
    "Category": ["Core", "Soft-core", "Shell", "Cloud"],
    "Count": [core, soft_core, shell, cloud],
    "Pct": [v/len(pres_abs)*100 for v in [core, soft_core, shell, cloud]],
})
summary.to_csv(os.path.join(panaroo_dir, "pangenome_summary.csv"), index=False)
print(f"\nSummary saved → {panaroo_dir}/pangenome_summary.csv")
PYEOF

echo ""
echo "Pangenome analysis complete."
echo "Results → $PANAROO_DIR/"
echo ""
echo "Next step: run build_dashboard.py to add DefenseFinder + pangenome figures."
