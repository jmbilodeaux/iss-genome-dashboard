#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# 02_run_defensefinder.sh
# Run DefenseFinder on all Earth and ISS genomes.
#
# DefenseFinder identifies bacterial immune systems (CRISPR-Cas, restriction-
# modification, Thoeris, Zorya, Druantia, AVAST, etc.)
#
# Requires:
#   pixi add defense-finder  (or: pip install defense-finder && defense-finder update)
#   Protein FASTA files (predicted by Prokka or downloaded with --include protein)
#
# Usage: bash analysis_pipeline/02_run_defensefinder.sh
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

GENOME_DIR="analysis_pipeline/genomes"
OUTDIR="analysis_pipeline/defensefinder_results"
mkdir -p "$OUTDIR"

# ── Step 1: Annotate genomes with Prokka to get protein FASTA ────────────────
# (Skip if you already have .faa files from datasets --include protein)
PROKKA_DIR="$OUTDIR/prokka"
mkdir -p "$PROKKA_DIR"

if command -v prokka &>/dev/null; then
  echo "Running Prokka annotations..."
  for fna in "$GENOME_DIR"/**/*.fna "$GENOME_DIR"/earth/*.fna; do
    [ -f "$fna" ] || continue
    prefix=$(basename "$fna" .fna)
    outsubdir="$PROKKA_DIR/$prefix"
    if [ -d "$outsubdir" ]; then
      echo "  Skipping $prefix (already annotated)"
      continue
    fi
    echo "  Annotating: $prefix"
    prokka --outdir "$outsubdir" --prefix "$prefix" \
           --norrna --notrna --force \
           "$fna" 2>/dev/null
  done
else
  echo "WARNING: prokka not found. Using downloaded protein FASTA files (.faa) directly."
  echo "Install with: pixi add prokka"
fi

# ── Step 2: Run DefenseFinder ─────────────────────────────────────────────────
if ! command -v defense-finder &>/dev/null; then
  echo "ERROR: defense-finder not found. Install with:"
  echo "  pip install defense-finder && defense-finder update"
  exit 1
fi

echo ""
echo "Running DefenseFinder on all protein FASTAs..."

# Collect all .faa files
FAA_FILES=()
while IFS= read -r -d $'\0' f; do
  FAA_FILES+=("$f")
done < <(find "$PROKKA_DIR" -name "*.faa" -print0 2>/dev/null)

# Also check for .faa from datasets download
while IFS= read -r -d $'\0' f; do
  FAA_FILES+=("$f")
done < <(find "$GENOME_DIR" -name "*.faa" -print0 2>/dev/null)

for faa in "${FAA_FILES[@]}"; do
  prefix=$(basename "$faa" .faa)
  outsubdir="$OUTDIR/$prefix"
  if [ -d "$outsubdir" ]; then
    echo "  Skipping $prefix (already done)"
    continue
  fi
  echo "  DefenseFinder: $prefix"
  defense-finder run --fasta "$faa" --out-dir "$outsubdir"
done

echo ""
echo "DefenseFinder complete → $OUTDIR/"

# ── Step 3: Merge all results into one TSV ────────────────────────────────────
MERGED="$OUTDIR/all_defense_systems.tsv"
echo "Merging results → $MERGED"

python3 - <<'PYEOF'
import os, glob, pandas as pd

results_dir = "analysis_pipeline/defensefinder_results"
dfs = []
for f in glob.glob(f"{results_dir}/**/*defense_finder_hmmer.tsv", recursive=True):
    genome = os.path.basename(os.path.dirname(f))
    df = pd.read_csv(f, sep="\t")
    df["Genome"] = genome
    dfs.append(df)

if dfs:
    merged = pd.concat(dfs, ignore_index=True)
    merged.to_csv(f"{results_dir}/all_defense_systems.tsv", sep="\t", index=False)
    print(f"Merged {len(dfs)} files → {len(merged)} defense system hits")
    print("\nDefense system types found:")
    if "type" in merged.columns:
        print(merged["type"].value_counts().to_string())
else:
    print("No DefenseFinder result files found. Check that annotations completed correctly.")
PYEOF
