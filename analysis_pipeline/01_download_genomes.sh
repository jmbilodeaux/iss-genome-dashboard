#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# 01_download_genomes.sh
# Download all 22 Earth counterpart genomes from NCBI.
# Requires: NCBI datasets CLI  (conda/pixi: ncbi-datasets-cli)
#           OR efetch from NCBI Entrez Direct (edirect)
#
# Usage: bash analysis_pipeline/01_download_genomes.sh
# ─────────────────────────────────────────────────────────────────────────────
set -euo pipefail

OUTDIR="analysis_pipeline/genomes/earth"
mkdir -p "$OUTDIR"

# Earth counterpart GCA accessions (from Table S1b)
ACCESSIONS=(
  GCA_038441175.1   # A. pittii
  GCA_031851455.1   # E. bugandensis (pair 1)
  GCA_043971365.1   # E. bugandensis (pair 2)
  GCA_046272195.1   # E. cancerogenus
  GCA_041110985.2   # E. ludwigii
  GCA_028743335.1   # E. coli
  GCA_026729635.4   # K. aerogenes
  GCA_029962225.1   # K. pneumoniae
  GCA_041861045.1   # K. quasipneumoniae (pair 1)
  GCA_030286285.1   # K. quasipneumoniae (pair 2)
  GCA_026684275.1   # K. quasipneumoniae (pair 3)
  GCA_014189265.1   # K. quasipneumoniae (pair 4)
  GCA_027570015.1   # K. piersonii
  GCA_002095315.1   # P. conspicua
  GCA_001444345.1   # S. aureus (pair 1)
  GCA_001594205.1   # S. aureus (pair 2)
  GCA_022226975.1   # S. aureus (pair 3)
  GCA_039636625.1   # S. aureus (pair 4)
  GCA_009912455.1   # S. aureus (pair 5)
  GCA_002633765.1   # S. aureus (pair 6)
  GCA_029917045.1   # S. haemolyticus
  GCA_007814725.1   # S. hominis
)

echo "Downloading ${#ACCESSIONS[@]} Earth genome assemblies..."

# Method 1: NCBI datasets CLI (preferred)
if command -v datasets &>/dev/null; then
  datasets download genome accession \
    "${ACCESSIONS[@]}" \
    --include genome,protein \
    --filename "$OUTDIR/earth_genomes.zip"
  cd "$OUTDIR" && unzip -o earth_genomes.zip && cd -
  # Rename and flatten: move all .fna files to earth/ with accession prefix
  find "$OUTDIR" -name "*.fna" | while read f; do
    acc=$(basename "$(dirname "$f")")
    cp "$f" "$OUTDIR/${acc}.fna"
  done
  echo "Download complete via datasets CLI."

# Method 2: efetch fallback
elif command -v efetch &>/dev/null; then
  for acc in "${ACCESSIONS[@]}"; do
    echo "  Fetching $acc ..."
    efetch -db assembly -id "$acc" -format fasta > "$OUTDIR/${acc}.fna"
    sleep 1  # NCBI rate limit
  done
  echo "Download complete via efetch."

else
  echo "ERROR: Neither 'datasets' nor 'efetch' found."
  echo "Install with:  pixi add ncbi-datasets-cli"
  echo "           or: conda install -c bioconda entrez-direct"
  exit 1
fi

echo ""
echo "Earth genomes downloaded → $OUTDIR/"
ls -lh "$OUTDIR/"*.fna 2>/dev/null | head -30
