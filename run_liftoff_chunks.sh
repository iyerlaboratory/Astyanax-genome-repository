#!/usr/bin/env bash
# Low-memory Liftoff: surface annotation -> Tinaja and Molino, one chromosome at a time.
# Each step aligns only one chromosome's genes to the matching cave chromosome (~55 Mb),
# so memory stays small. Safe to stop (Ctrl+C) and re-run: finished chromosomes are skipped.
#
# Usage (from ~/Astyanax, inside the liftoff conda env):
#   caffeinate -i bash run_liftoff_chunks.sh [threads]        # default 4 threads
set -uo pipefail
THREADS="${1:-4}"
ROOT="$(pwd)"; CH="$ROOT/chunks"; OUT="$ROOT/liftoff"; W="$ROOT/work"
S="$W/surface/ncbi_dataset/data/GCF_023375975.1"
mkdir -p "$OUT" "$CH"

# Free space: remove leftovers from the earlier whole-genome attempt (not needed here)
rm -rf "$W/tinaja_intermediate" "$W/molino_intermediate" "$S/genomic.gff_db"
rm -f "$OUT"/*/chr*.gff3 "$CH"/surface/*.gff_db     # first-pass outputs / temp databases from earlier runs

# Step 0: split genomes + annotation into one file per chromosome (only the first time)
split () {  # name fasta [gff]
  if [ -s "$CH/$1/chr25.fa" ] && [ -s "$CH/$1/chrom_ids.tsv" ]; then return; fi
  echo "Splitting $1 by chromosome... $(date '+%H:%M:%S')"
  rm -rf "$CH/$1"; python3 "$ROOT/scripts/split_by_chrom.py" "$2" "$CH/$1" ${3:-} || exit 1
}
[ -d "$W" ] || [ -s "$CH/molino/chr25.fa" ] || { echo "Genome files missing: unzip raw/*.zip into work/ first"; exit 1; }
split surface "$S/GCF_023375975.1_AstMex3_surface_genomic.fna" "$S/genomic.gff"
split tinaja  "$W/tinaja/ncbi_dataset/data/GCA_023375835.1/GCA_023375835.1_AstMex3_Tinaja_genomic.fna"
split molino  "$W/molino/ncbi_dataset/data/GCA_023375845.1/GCA_023375845.1_AstMex3_Molino_genomic.fna"

# Step 1: Liftoff per chromosome
for target in tinaja molino; do
  mkdir -p "$OUT/$target"
  for n in $(seq 1 25); do
    c="chr$n"
    done_file="$OUT/$target/$c.gff3_polished"
    if [ -s "$done_file" ]; then echo "[$target $c] already done, skipping"; continue; fi
    echo "[$target $c] started $(date '+%H:%M:%S')"
    tmp="$OUT/$target/tmp_$c"
    rm -rf "$tmp" "$CH/surface/$c.gff_db"          # clear leftovers from an interrupted run
    if liftoff \
        -g "$CH/surface/$c.gff" \
        -o "$OUT/$target/$c.gff3" \
        -u "$OUT/$target/$c.unmapped.txt" \
        -dir "$tmp" -p "$THREADS" -copies -polish \
        "$CH/$target/$c.fa" "$CH/surface/$c.fa" > "$OUT/$target/$c.log" 2>&1
    then
      rm -rf "$tmp" "$OUT/$target/$c.gff3" "$CH/surface/$c.gff_db"   # keep only the _polished result
      echo "[$target $c] finished $(date '+%H:%M:%S')  genes: $(awk '$3=="gene"' "$done_file" | wc -l)  unmapped: $(wc -l < "$OUT/$target/$c.unmapped.txt")"
    else
      echo "[$target $c] FAILED - see $OUT/$target/$c.log"; exit 1
    fi
  done
  # Step 2: merge the 25 chromosomes into one file per cave genome
  { echo "##gff-version 3"; for n in $(seq 1 25); do grep -v '^#' "$OUT/$target/chr$n.gff3_polished"; done; } > "$OUT/$target.liftoff.gff3"
  cat "$OUT"/$target/chr*.unmapped.txt > "$OUT/$target.unmapped.txt"
  echo "=== $target complete: $(awk '$3=="gene"' "$OUT/$target.liftoff.gff3" | wc -l) genes lifted, $(wc -l < "$OUT/$target.unmapped.txt") unmapped ==="
done
