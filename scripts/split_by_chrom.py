"""Split genome FASTA (and optionally a GFF) into one file per chromosome.
usage: split_by_chrom.py genome.fna outdir [annotation.gff]
Writes outdir/chrN.fa (and chrN.gff), plus outdir/chrom_ids.tsv (chrN<TAB>accession)."""
import sys, os, re
fna, out = sys.argv[1], sys.argv[2]; gff = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
acc2chr = {}; fh = None
with open(fna) as f:
    for line in f:
        if line[0] == '>':
            if fh: fh.close(); fh = None
            acc = line[1:].split()[0]
            m = re.search(r'chromosome (\w+)', line)
            if m:
                c = 'chr' + m.group(1); acc2chr[acc] = c
                fh = open(os.path.join(out, c + '.fa'), 'w')
        if fh: fh.write(line)
if fh: fh.close()
with open(os.path.join(out, 'chrom_ids.tsv'), 'w') as t:
    for a, c in acc2chr.items(): t.write(f'{c}\t{a}\n')
if gff:
    outs = {c: open(os.path.join(out, c + '.gff'), 'w') for c in acc2chr.values()}
    for o in outs.values(): o.write('##gff-version 3\n')
    unpl = open(os.path.join(out, 'unplaced.gff'), 'w'); unpl.write('##gff-version 3\n')
    with open(gff) as f:
        for line in f:
            if line[0] == '#': continue
            c = acc2chr.get(line.split('\t', 1)[0])
            (outs[c] if c else unpl).write(line)
    for o in outs.values(): o.close()
    unpl.close()
print('done', out, len(acc2chr), 'chromosomes')
