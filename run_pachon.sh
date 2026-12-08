#!/usr/bin/env bash
# Add the Pachón cave genome (AMEX_1.1, GCA_019721115.1) to the analysis, using the same
# steps as Tinaja and Molino. Its chromosome numbers were checked against AstMex3_surface (25/25 match).
#   Step 1  split the Pachón genome by chromosome
#   Step 2  Liftoff, chromosome by chromosome (surface genes -> Pachón)
#   Step 3  Liftoff pass 2: genome-wide search for genes step 2 could not place
#   Step 4  minimap2 alignment per chromosome (SNPs and indels for the browser)
# Safe to stop (Ctrl+C) and re-run: finished pieces are skipped.
# Usage (from the Astyanax folder, inside the liftoff conda env):
#   caffeinate -i bash run_pachon.sh [threads]      # default 4
set -uo pipefail
T=pachon; THREADS="${1:-4}"
ROOT="$(pwd)"; CH="$ROOT/chunks"; OUT="$ROOT/liftoff/$T"; P2="$ROOT/pass2"; AL="$ROOT/align/$T"
FNA="ncbi_dataset/data/GCA_019721115.1/GCA_019721115.1_AMEX_1.1_genomic.fna"
SFNA="ncbi_dataset/data/GCF_023375975.1/GCF_023375975.1_AstMex3_surface_genomic.fna"
mkdir -p "$OUT" "$P2/genomes" "$P2/$T" "$AL"
command -v liftoff >/dev/null && command -v minimap2 >/dev/null || { echo "Run: conda activate liftoff"; exit 1; }

# ---- Step 1: unzip + split ----
if [ ! -s "$P2/genomes/$T.fa" ]; then
  echo "Unzipping Pachón genome... $(date '+%H:%M:%S')"
  unzip -p "$ROOT/raw/pachon.zip" "$FNA" > "$P2/genomes/$T.fa.part" && mv "$P2/genomes/$T.fa.part" "$P2/genomes/$T.fa" || exit 1
fi
if [ ! -s "$CH/$T/chr25.fa" ]; then
  echo "Splitting by chromosome... $(date '+%H:%M:%S')"
  rm -rf "$CH/$T"; python3 "$ROOT/scripts/split_by_chrom.py" "$P2/genomes/$T.fa" "$CH/$T" || exit 1
fi

# ---- Step 2: Liftoff per chromosome ----
for n in $(seq 1 25); do
  c="chr$n"; done_file="$OUT/$c.gff3_polished"
  if [ -s "$done_file" ]; then echo "[liftoff $c] done, skipping"; continue; fi
  echo "[liftoff $c] started $(date '+%H:%M:%S')"
  tmp="$OUT/tmp_$c"; rm -rf "$tmp" "$CH/surface/$c.gff_db"
  if liftoff -g "$CH/surface/$c.gff" -o "$OUT/$c.gff3" -u "$OUT/$c.unmapped.txt" -dir "$tmp" \
       -p "$THREADS" -copies -polish "$CH/$T/$c.fa" "$CH/surface/$c.fa" > "$OUT/$c.log" 2>&1; then
    rm -rf "$tmp" "$OUT/$c.gff3" "$CH/surface/$c.gff_db" "$CH/$T/$c.fa.mmi"
    echo "[liftoff $c] finished $(date '+%H:%M:%S')  genes: $(awk '$3=="gene"' "$done_file" | wc -l)  unmapped: $(wc -l < "$OUT/$c.unmapped.txt")"
  else echo "[liftoff $c] FAILED - see $OUT/$c.log"; exit 1; fi
done
{ echo "##gff-version 3"; for n in $(seq 1 25); do grep -v '^#' "$OUT/chr$n.gff3_polished"; done; } > "$ROOT/liftoff/$T.liftoff.gff3"
cat "$OUT"/chr*.unmapped.txt > "$ROOT/liftoff/$T.unmapped.txt"
echo "=== Liftoff per chromosome complete: $(awk '$3=="gene"' "$ROOT/liftoff/$T.liftoff.gff3" | wc -l) genes, $(wc -l < "$ROOT/liftoff/$T.unmapped.txt") unmapped ==="

# ---- Step 3: Liftoff pass 2 (genome-wide) ----
if [ ! -s "$P2/$T/pass2.gff3_polished" ]; then
  if [ ! -s "$P2/genomes/surface.fa" ]; then echo "Unzipping surface genome..."; unzip -p "$ROOT/raw/surface.zip" "$SFNA" > "$P2/genomes/surface.fa.part" && mv "$P2/genomes/surface.fa.part" "$P2/genomes/surface.fa" || exit 1; fi
  python3 "$ROOT/scripts/make_pass2_gff.py" "$CH/surface" "$OUT" "$P2/$T/genes.gff" || exit 1
  echo "[pass 2] started $(date '+%H:%M:%S')"
  rm -rf "$P2/$T/tmp" "$P2/$T/genes.gff_db"
  if liftoff -g "$P2/$T/genes.gff" -o "$P2/$T/pass2.gff3" -u "$P2/$T/pass2.unmapped.txt" -dir "$P2/$T/tmp" \
       -p "$THREADS" -copies -polish "$P2/genomes/$T.fa" "$P2/genomes/surface.fa" > "$P2/$T/pass2.log" 2>&1; then
    rm -rf "$P2/$T/tmp" "$P2/$T/pass2.gff3" "$P2/$T/genes.gff_db" "$P2/genomes/$T.fa.mmi"
    echo "[pass 2] finished $(date '+%H:%M:%S'): $(awk '$3=="gene"' "$P2/$T/pass2.gff3_polished" | wc -l) found elsewhere, $(wc -l < "$P2/$T/pass2.unmapped.txt") still not found"
  else echo "[pass 2] FAILED - see $P2/$T/pass2.log"; exit 1; fi
else echo "[pass 2] done, skipping"; fi

# ---- Step 4: base-level alignment per chromosome ----
for n in $(seq 1 25); do
  c="chr$n"; f="$AL/$c.paf.gz"
  if [ -s "$f" ]; then echo "[align $c] done, skipping"; continue; fi
  echo "[align $c] started $(date '+%H:%M:%S')"
  if minimap2 -c -x asm5 --cs --secondary=no -t "$THREADS" "$CH/surface/$c.fa" "$CH/$T/$c.fa" 2> "$AL/$c.log" | gzip > "$f.part" && [ -s "$f.part" ]; then
    mv "$f.part" "$f"; echo "[align $c] finished $(date '+%H:%M:%S')"
  else rm -f "$f.part"; echo "[align $c] FAILED - see $AL/$c.log"; exit 1; fi
done

# ---- Clean up temporary genome copies (originals stay in raw/) ----
rm -f "$P2"/genomes/*.fa "$P2"/genomes/*.fai "$P2"/genomes/*.mmi "$CH"/*/chr*.fa.mmi
echo "=== Pachón complete ==="
