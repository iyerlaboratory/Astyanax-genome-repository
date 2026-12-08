# Astyanax Genome Browser

A static web browser for the Mexican tetra (*Astyanax mexicanus*) that compares the AstMex3 surface
genome with three cavefish genomes (Tinaja, Molino, Pachón), gene by gene. Its main job is to show
where surface and cave genomes are conserved, so PCR primers and CRISPR guides can be placed in
SNP/indel-free sequence that works in all fish.

For each of the 25,997 protein-coding genes on the 25 chromosomes it shows: gene map with cave
difference tracks, primer finder (genomic or cDNA), CRISPR guide finder (SpCas9 NGG, cave
differences per guide), genomic context and synteny, an exon-by-exon sequence navigator with a 10 kb
5′ region (CpG islands, TATA boxes, TSS), and mRNA / CDS / protein sequences with a protein alignment
for every fish.

## Assemblies

| Key | Assembly | Accession | Role |
|---|---|---|---|
| surface | AstMex3_surface | GCF_023375975.1 | Reference: RefSeq annotation and coordinates |
| tinaja | AstMex3_Tinaja | GCA_023375835.1 | Cave |
| molino | AstMex3_Molino | GCA_023375845.1 | Cave |
| pachon | AMEX_1.1 | GCA_019721115.1 | Cave |

Coordinates are AstMex3 surface, 1-based inclusive.

## Using the browser

Open `site/index.html` through a local web server (browsers block the data files when the page is
opened directly from disk):

```bash
cd site && python3 -m http.server 8000
```

then go to http://localhost:8000. The `index.html` at the top of this repository forwards to `site/`,
so the browser also works as a GitHub Pages site (Settings → Pages → deploy from `main`, root folder).

## Contents

| Path | What it is |
|---|---|
| `site/index.html` | The whole web page (inline JS/CSS). Reads gzip+base64 JSON from `site/data/`. |
| `site/data/` | Website data (~218 MB, 232 JSON files): gene shards `chrN_k.json`, `index.json`, `context.json`, `caveloc.json`. |
| `site/MANIFEST.sha256` | Checksums of the data files (`cd site && shasum -a 256 -c MANIFEST.sha256`). |
| `scripts/`, `run_*.sh` | Genome pipeline: split by chromosome, Liftoff of the surface annotation to each cave genome (per chromosome, then genome-wide for unplaced genes), minimap2 `asm5` alignments for SNPs and indels. |
| `browser_build/`, `run_browser_build.sh` | Turn the pipeline output into `site/data/` (see below). |

## Rebuilding the data

The genomes and pipeline outputs (several GB) are not in this repository. Download the four
assemblies from NCBI Datasets into `raw/` (`surface.zip`, `tinaja.zip`, `molino.zip`, `pachon.zip`),
and unzip the surface, Tinaja and Molino zips into `work/surface/`, `work/tinaja/`, `work/molino/`.
Then, inside a conda environment with `liftoff` and `minimap2`:

```bash
caffeinate -i bash run_liftoff_chunks.sh     # Liftoff per chromosome (Tinaja, Molino)
caffeinate -i bash run_liftoff_pass2.sh      # genome-wide Liftoff for genes not placed yet
caffeinate -i bash run_align_chunks.sh       # minimap2 alignments (Tinaja, Molino)
caffeinate -i bash run_pachon.sh             # all of the above for Pachón
bash run_browser_build.sh                    # site data -> site_build/data/ (plain Python 3)
```

`run_browser_build.sh` writes to `site_build/data/` and never touches `site/`; copy it over with
`rsync -a --delete site_build/data/ site/data/` once checked.
