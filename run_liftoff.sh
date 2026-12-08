#!/usr/bin/env bash
# Astyanax mexicanus genome browser: lift the AstMex3_surface RefSeq annotation
# onto the Tinaja and Molino cave assemblies with Liftoff.
#
# Expected layout (run this script from inside ~/astyanax_browser):
#   ~/astyanax_browser/
#     raw/surface.zip  raw/tinaja.zip  raw/molino.zip   <- NCBI Datasets downloads
#     run_liftoff.sh                                    <- this script
#
# One-time setup (conda/mamba):
#   conda create -n liftoff -c bioconda -c conda-forge liftoff ncbi-datasets-cli -y
#   conda activate liftoff
#
# Usage:
#   cd ~/astyanax_browser && bash run_liftoff.sh [threads]
set -euo pipefail

THREADS="${1:-8}"
ROOT="$(pwd)"
RAW="$ROOT/raw"
WORK="$ROOT/work"
OUT="$ROOT/liftoff"
mkdir -p "$WORK" "$OUT"

# 1. Unpack the NCBI Datasets zips (each goes to its own folder)
for s in surface tinaja molino; do
  if [ ! -d "$WORK/$s" ]; then
    unzip -q "$RAW/$s.zip" -d "$WORK/$s"
  fi
done

# Locate files inside the Datasets folder structure
REF_FA=$(ls "$WORK"/surface/ncbi_dataset/data/GCF_023375975.1/GCF_*_genomic.fna)
REF_GFF="$WORK/surface/ncbi_dataset/data/GCF_023375975.1/genomic.gff"
TIN_FA=$(ls "$WORK"/tinaja/ncbi_dataset/data/GCA_023375835.1/GCA_*_genomic.fna)
MOL_FA=$(ls "$WORK"/molino/ncbi_dataset/data/GCA_023375845.1/GCA_*_genomic.fna)

echo "Reference FASTA: $REF_FA"
echo "Reference GFF:   $REF_GFF"
echo "Tinaja FASTA:    $TIN_FA"
echo "Molino FASTA:    $MOL_FA"

# 2. Run Liftoff for each cave genome
#   -copies   also find extra gene copies in the target (useful for duplications)
#   -polish   re-aligns exons to fix broken CDS/start/stop codons -> *_polished file
#   -u        list of genes that could not be mapped (likely deleted/divergent in cave)
run_lift () {
  local name="$1" target="$2"
  echo "=== Liftoff: surface -> $name ==="
  liftoff \
    -g "$REF_GFF" \
    -o "$OUT/${name}.liftoff.gff3" \
    -u "$OUT/${name}.unmapped.txt" \
    -dir "$WORK/${name}_intermediate" \
    -p "$THREADS" \
    -copies -polish \
    "$target" "$REF_FA"
}

# Remove any half-built annotation database from an interrupted run (Liftoff would reuse it)
rm -f "${REF_GFF}_db"
rm -rf "$WORK"/*_intermediate

run_lift tinaja "$TIN_FA"
run_lift molino "$MOL_FA"

# 3. Quick summary
for s in tinaja molino; do
  f="$OUT/${s}.liftoff.gff3_polished"
  [ -f "$f" ] || f="$OUT/${s}.liftoff.gff3"
  echo "--- $s ---"
  echo "genes lifted:   $(awk '$3=="gene"' "$f" | wc -l)"
  echo "genes unmapped: $(wc -l < "$OUT/${s}.unmapped.txt")"
done
echo "Done. Send me the folder: $OUT (plus raw/)."
