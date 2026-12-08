"""Build the annotation subset for Liftoff pass 2 (genome-wide search).

Selects, from the surface RefSeq annotation (already split in chunks/surface/):
  * genes that pass 1 could not place on the same-numbered cave chromosome
    (liftoff/<target>/chr*.unmapped.txt), and
  * all genes on surface unplaced scaffolds (chunks/surface/unplaced.gff),
excluding tRNA and rRNA genes (large multi-copy families, not useful here),
together with all of their child features (transcripts, exons, CDS ...).

usage: make_pass2_gff.py <chunks/surface dir> <liftoff/<target> dir> <out.gff>
"""
import sys, os, glob, re

surf_dir, lift_dir, out_path = sys.argv[1:4]
SKIP_BIOTYPES = {"tRNA", "rRNA"}

wanted = set()
for f in glob.glob(os.path.join(lift_dir, "chr*.unmapped.txt")):
    with open(f) as fh:
        wanted.update(l.strip() for l in fh if l.strip())

gff_files = sorted(glob.glob(os.path.join(surf_dir, "chr*.gff")))
unplaced = os.path.join(surf_dir, "unplaced.gff")


def attr(col9, key):
    m = re.search(r"(?:^|;)" + key + r"=([^;]+)", col9.strip())
    return m.group(1) if m else None


def lines(path):
    with open(path) as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            yield l


# Pass A: decide which top-level genes to keep
keep = set()
stats = {"pass1_unmapped": 0, "unplaced_scaffold": 0, "skipped_trna_rrna": 0}
for path in gff_files + [unplaced]:
    is_unplaced = path == unplaced
    for l in lines(path):
        p = l.split("\t")
        if len(p) < 9 or p[2] not in ("gene", "pseudogene"):
            continue
        gid = attr(p[8], "ID")
        if not (is_unplaced or gid in wanted):
            continue
        if attr(p[8], "gene_biotype") in SKIP_BIOTYPES:
            stats["skipped_trna_rrna"] += 1
            continue
        keep.add(gid)
        stats["unplaced_scaffold" if is_unplaced else "pass1_unmapped"] += 1

# Pass B: write kept genes plus all descendants (parents always precede children in RefSeq GFF)
n = 0
with open(out_path, "w") as out:
    out.write("##gff-version 3\n")
    for path in gff_files + [unplaced]:
        for l in lines(path):
            p = l.split("\t")
            if len(p) < 9:
                continue
            fid = attr(p[8], "ID")
            parents = (attr(p[8], "Parent") or "").split(",")
            if fid in keep or any(x in keep for x in parents if x):
                if fid:
                    keep.add(fid)
                out.write(l)
                n += 1

print(f"{os.path.basename(lift_dir)}: {stats['pass1_unmapped']} pass-1 unmapped + "
      f"{stats['unplaced_scaffold']} unplaced-scaffold genes "
      f"(skipped {stats['skipped_trna_rrna']} tRNA/rRNA); {n} GFF lines -> {out_path}")
