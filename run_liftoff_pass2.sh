#!/usr/bin/env bash
# Liftoff pass 2: search the WHOLE cave genome for surface genes that pass 1
# (chromosome-by-chromosome) could not place, plus genes on surface unplaced scaffolds.
# Genes found here are on a different chromosome / unplaced scaffold in the cave assembly
# ("relocated"); genes still not found are the real candidates for loss.
#
# Needs more memory than pass 1 (whole-genome index, roughly 5-8 GB), so it uses 2 threads.
# Usage (from the Astyanax folder, inside the liftoff conda env):
#   caffeinate -i bash run_liftoff_pass2.sh [threads]
set -uo pipefail
THREADS="${1:-2}"
ROOT="$(pwd)"; P2="$ROOT/pass2"; RAW="$ROOT/raw"
mkdir -p "$P2/genomes"

# Old alignment indexes from pass 1 are not needed any more (~7 GB)
rm -f "$ROOT"/chunks/*/chr*.fa.mmi

# 1. Unzip the three full genomes (only once; originals stay in raw/)
get () {  # zip  path-inside-zip  output-name
  [ -s "$P2/genomes/$3" ] && return
  echo "Unzipping $3 ..."
  unzip -p "$RAW/$1" "$2" > "$P2/genomes/$3.part" && mv "$P2/genomes/$3.part" "$P2/genomes/$3"
}
get surface.zip ncbi_dataset/data/GCF_023375975.1/GCF_023375975.1_AstMex3_surface_genomic.fna surface.fa
get tinaja.zip  ncbi_dataset/data/GCA_023375835.1/GCA_023375835.1_AstMex3_Tinaja_genomic.fna tinaja.fa
get molino.zip  ncbi_dataset/data/GCA_023375845.1/GCA_023375845.1_AstMex3_Molino_genomic.fna molino.fa

for target in tinaja molino; do
  out="$P2/$target"; mkdir -p "$out"
  if [ -s "$out/pass2.gff3_polished" ]; then echo "[$target] pass 2 already done, skipping"; continue; fi

  # 2. Annotation subset: pass-1 unmapped genes + unplaced-scaffold genes (no tRNA/rRNA)
  python3 "$ROOT/scripts/make_pass2_gff.py" "$ROOT/chunks/surface" "$ROOT/liftoff/$target" "$out/genes.gff" || exit 1

  # 3. Liftoff against the whole cave genome
  echo "[$target] Liftoff pass 2 started $(date '+%H:%M:%S')"
  rm -rf "$out/tmp" "$out/genes.gff_db"
  if liftoff -g "$out/genes.gff" -o "$out/pass2.gff3" -u "$out/pass2.unmapped.txt" \
       -dir "$out/tmp" -p "$THREADS" -copies -polish \
       "$P2/genomes/$target.fa" "$P2/genomes/surface.fa" > "$out/pass2.log" 2>&1
  then
    rm -rf "$out/tmp" "$out/pass2.gff3" "$out/genes.gff_db" "$P2/genomes/$target.fa.mmi"
    echo "[$target] finished $(date '+%H:%M:%S'): $(awk '$3=="gene"' "$out/pass2.gff3_polished" | wc -l) genes found elsewhere, $(wc -l < "$out/pass2.unmapped.txt") still not found"
  else
    echo "[$target] FAILED - see $out/pass2.log"; exit 1
  fi
done

# 4. Clean up the unzipped genomes once both are done (raw/ zips are kept)
if [ -s "$P2/tinaja/pass2.gff3_polished" ] && [ -s "$P2/molino/pass2.gff3_polished" ]; then
  rm -f "$P2"/genomes/*.fa "$P2"/genomes/*.fai "$P2"/genomes/*.mmi
  echo "=== Pass 2 complete for both cave genomes ==="
fi
