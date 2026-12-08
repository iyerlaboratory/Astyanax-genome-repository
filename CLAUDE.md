# Astyanax mexicanus genome browser

Tomas (Ph.D. student, Biochemistry & Cell Biology, Rice University) is building a web-based genome
browser for the Mexican tetra, comparing the AstMex3 surface genome with several cavefish genomes.
He is a biologist, not a software engineer: explain steps in plain language, and give exact
Terminal commands when he has to run something himself.

## Goal

A full genome browser (not just a primer tool) whose main job is to show **conservation between
surface and cave genomes**, so primers can be placed in conserved, SNP/indel-free regions that
amplify a gene in all fish.

- Focus on protein-coding genes; non-coding genes are kept in the annotation too.
- Primer design: genomic DNA by default, with a user-selectable genomic / cDNA mode.
- CRISPR design: at least a SpCas9 PAM (NGG) search inside genes. Not built yet.

## Assemblies

| Key | Assembly | Accession | Role |
|---|---|---|---|
| surface | AstMex3_surface | GCF_023375975.1 | Reference: RefSeq annotation, coordinates for everything |
| tinaja | AstMex3_Tinaja | GCA_023375835.1 | Cave |
| molino | AstMex3_Molino | GCA_023375845.1 | Cave |
| pachon | AMEX_1.1 (Pachón) | GCA_019721115.1 | Cave (added 26 Nov 2026; chromosome numbers match surface 25/25) |
| sabinas | Astyanax_mexicanus-2.0 (Rio Sabinas surface) | GCA_000372685.2 | Downloaded, not used yet: chromosome numbers do NOT match AstMex3 |
| pachon_old | Astyanax_mexicanus-1.0.2 | GCA_004802775.1 | Downloaded, not used: 10,735 scaffolds, no chromosomes, low priority |

All cave work uses the 25 numbered chromosomes; surface chrN is aligned to cave chrN.

## Pipeline (what has been run)

Run from this folder, inside `conda activate liftoff`, wrapped in `caffeinate -i` (long jobs on a Mac).
Every script skips finished pieces, so it is safe to stop and re-run.

1. `scripts/split_by_chrom.py` – split genome FASTA (and surface GFF) into `chunks/<fish>/chrN.fa|gff`
   plus `chrom_ids.tsv` and `unplaced.gff`.
2. `run_liftoff_chunks.sh` – Liftoff surface → cave, one chromosome at a time (`-copies -polish`),
   to keep memory low. Output `liftoff/<cave>/chrN.gff3_polished`, merged to `liftoff/<cave>.liftoff.gff3`.
3. `run_liftoff_pass2.sh` – genome-wide Liftoff for genes pass 1 could not place, plus surface
   unplaced-scaffold genes (no tRNA/rRNA; subset made by `scripts/make_pass2_gff.py`).
   Output `pass2/<cave>/`. Genes found here are "relocated"; genes still missing are loss candidates.
4. `run_align_chunks.sh` – minimap2 `-x asm5 --cs` per chromosome → `align/<cave>/chrN.paf.gz`
   (SNPs/indels for the browser).
5. `run_pachon.sh` – steps 1–4 for Pachón in one script.
6. `run_liftoff.sh` – the original whole-genome attempt; superseded (too much memory). Keep for reference only.

## Browser build (`browser_build/`)

Run everything with `bash run_browser_build.sh` (≈5–10 min, plain Python 3, no conda needed).
Output goes to `site_build/data/`; the live `site/` is never touched. Copy over with
`rsync -a --delete site_build/data/ site/data/` once checked. Rebuilt 28 Nov 2026: all three caves,
promoters included, and the output matched the live site's 232 data files exactly.

- `common.py` – shared paths (all relative to this folder), cave list `CAVES` (tinaja t, molino m,
  pachon p), `pack()`/`unpack()` for the gzip+base64 format. Add a new cave here.
- `build_index.py` – surface RefSeq GFF (args or stdin) → `surface/genes.json` (gene index).
- `build_models.py` – surface GFF → `surface/models.json` (transcripts, exons, CDS).
- `combine_liftoff_status.py` – per cave, per gene: same_chr / relocated / placed_from_unplaced
  (+ `_overlaps_other`) / not_found, with cave location → `gene_status.json`.
- `extract_regions.py` – per protein-coding gene: exons ±300 bp, 10 kb upstream / 1 kb downstream, and a
  5′ window (−10,000/+200) around each transcript TSS (holds the −1,000/+200 promoter)
  → `regions/chrN.json` (soft-masked case kept). Changed from 1 kb on 1 Dec 2026 (site data 161 → 278 MB).
- `call_variants.py` – PAF cs tags → per-gene differences and uncovered gaps for t/m/p → `genevar/chrN.json`.
- `build_site_data.py` – shards `chrN_k.json` (120 genes each), `index.json` (21 columns, listed in
  `INDEX_FIELDS`), `context.json`, `caveloc.json`. Since 1 Dec 2026 shards are "pooled": overlapping
  sequence and cave differences stored once per shard, genes point into the pool (`pool_shard`/`unpool`,
  every shard self-checked during the build; the page rebuilds genes with `geneData`). Saves ~24%.

## The website

- Live version: claude.ai artifact "Astyanax Genome Browser" (https://claude.ai/artifact/Nc3eYwBfBt6igPeGRgyFHC).
  Static site: `index.html` (~64 KB, all JS/CSS inline) + `data/` (≈218 MB of JSON shards with the 10 kb 5′ regions, pooled format:
  `chrN_k.json`, `index.json`, `context.json`, `caveloc.json`).
- **Artifact limits:** one version may hold at most 256 MiB in total, and only text/image/font/media
  file types are served (no `.gz` or other binary data), so data stays gzip+base64 JSON. Uploads go in
  batches of ≤60 MB (`files` map, same `file_path`). Live = version 27 (1 Dec 2026), ~38 MB headroom.
- Local copy: `site/index.html` + `site/data/` (checksums in `site/MANIFEST.sha256`). Test locally with `cd site && python3 -m http.server 8000`, then open http://localhost:8000.
- Features so far: gene search and map, cave difference tracks (Tinaja, Molino, Pachón), primer
  finder (genomic/cDNA), genomic context panel, three-strip synteny view, exon-by-exon sequence
  navigator (first view = 10 kb 5′ region of the selected transcript, CpG islands / TATA / TSS marked;
  the separate promoter views were removed 1 Dec 2026; gene map and genomic primers use only the
  core regions: exons ±300, promoters, 1 kb flanks), Sequences tab (mRNA/CDS/protein for every fish, plus a Clustal-format protein
  alignment computed in the browser (BLOSUM62, BLAST gap costs 11 + L): each cave protein aligned to
  surface, merged on surface positions; BLOSUM62 score per cave (% of surface self-score) and every
  substitution with its matrix value; copy or download `.aln`; the "Protein vs surface" column counts substitutions,
  indels, unknown X, premature stops from this alignment. Published to the live artifact 1 Dec 2026
  (version 20; 10 kb 5′ region + pooled data in version 27) with the `downloads` capability: there the alignment saves as `.aln.txt` (viewer
  doesn't allow `.aln`); locally it saves as `.aln`), Promoters tab removed 1 Dec 2026 (promoters are still computed in the page for the CpG / TATA / TSS marks in the 5′ view). 25,997 protein-coding genes on 25 chromosomes.

## Open to-do items

Full list: claude.ai doc "Astyanax Genome Browser — to-do list" (https://claude.ai/artifact/UTLNMPW3CfDBgmBRiEVNZp).
- **Next:** liver chromatin tracks from Krishnan et al. 2022 (Nat Genet; GEO GSE153049 ChIP peaks
  H3K4me3/H3K27ac/H3K27me3 for surface, Pachón, Tinaja; GSE153048 ATAC). Peaks are on the old
  Astyanax_mexicanus-2.0 assembly → align it (`raw/sabinas.zip`) to AstMex3 with minimap2, lift
  peaks with `paftools.js liftover`, add tracks + promoter support. Check: hpdb element should carry
  the cave deletion (IRF2 site) in Pachón and Tinaja. Files go in `chromatin/`.
- Base-level alignment for relocated genes (~1,200 Tinaja, 2,100 Molino, 750 Pachón; e.g. hsf1 shows "unverified").
- CRISPR guide finder: step 1 done 1 Dec 2026 - "CRISPR guides" tab lists every 20 nt + NGG site
  (both strands) whose cut site (3 bp 5' of the PAM) is in the CDS or exons of the selected
  transcript; click a row to show it on the map and sequence. Verified against an independent
  scan of the shard data (oca2: 274 CDS sites, all 23-mers correct).
  Step 2 done: per-guide cave comparison over the whole 23-mer (seed = the 12 bases next to the
  PAM, flagged with "!"), plus GC 30-80% and no-TTTT filters, both on by default. Labels checked
  against an independent decode of the shard variant list (274/274 match).
  Next: off-target counts (needs sequence beyond each gene's stored regions - decide the approach).
- Guided primer design: done 1 Dec 2026 – fixed forward/reverse primers (pasted, conservation reported,
  partner matched to its Tm). An "amplify exons A–B" option was tried and removed (unclear to use).
  Still open: free forward/reverse zones by coordinate, long-range products across unstored introns.
- Whole-locus viewer (introns ±10 kb; ~450–600 MB of data). Decision pending: read from the drive locally vs host.
- Divergence page: coding SNPs/kb vs surface — Tinaja 3.19, Pachón 3.04, Molino 2.72; Tinaja–Pachón 1.87.
- Cave-side gene strip in the synteny view.

## Working rules

- **Never modify or delete `raw/`** (original NCBI downloads). Other large outputs (`chunks/`,
  `liftoff/`, `pass2/`, `align/`) took hours to compute: don't delete them without asking.
- Large data stays out of git (see `.gitignore`); commit code, configs and small summaries only.
- Computer: Mac, 16 GB RAM, nearly full internal disk – keep big files on this external drive.
  Prefer low-memory approaches (per-chromosome processing, streaming); default 4 threads.
- Use Python standard library where possible; tools available in the `liftoff` env: liftoff, minimap2.
- Coordinates: surface AstMex3, 1-based inclusive unless stated.
