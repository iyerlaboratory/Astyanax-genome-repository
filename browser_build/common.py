"""Shared settings for the browser build scripts.

All paths are relative to the Astyanax project folder (the parent of browser_build/),
so the scripts work no matter which folder you run them from.
"""
import base64, gzip, json, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BB = os.path.join(ROOT, 'browser_build')

SURFACE = os.path.join(BB, 'surface')          # genes.json, models.json
REGIONS = os.path.join(BB, 'regions')          # regions/chrN.json   (extract_regions.py)
GENEVAR = os.path.join(BB, 'genevar')          # genevar/chrN.json   (call_variants.py)
STATUS = os.path.join(BB, 'gene_status.json')  # (combine_liftoff_status.py)

CHUNKS = os.path.join(ROOT, 'chunks')
LIFTOFF = os.path.join(ROOT, 'liftoff')
PASS2 = os.path.join(ROOT, 'pass2')
ALIGN = os.path.join(ROOT, 'align')

# Cave genomes in the order the website shows them: (folder name, one-letter key used in the site data)
CAVES = [('tinaja', 't'), ('molino', 'm'), ('pachon', 'p')]

CHROMS = [str(n) for n in range(1, 26)]


def p(*parts):
    return os.path.join(ROOT, *parts)


def load_json(path):
    with open(path) as f:
        return json.load(f)


def dump_json(obj, path):
    with open(path, 'w') as f:
        json.dump(obj, f, separators=(',', ':'))


def pack(obj):
    """gzip + base64 wrapper read by the website's unz() function."""
    raw = json.dumps(obj, separators=(',', ':')).encode()
    return {'z': base64.b64encode(gzip.compress(raw, 9)).decode()}


def unpack(obj):
    return json.loads(gzip.decompress(base64.b64decode(obj['z'])))


def read_fasta_one(path):
    """Sequence of a single-record FASTA file (case kept as in the file)."""
    with open(path) as f:
        f.readline()
        return f.read().replace('\n', '')


def chrom_ids(fish):
    """{accession: 'N'} for a fish, from chunks/<fish>/chrom_ids.tsv."""
    out = {}
    with open(os.path.join(CHUNKS, fish, 'chrom_ids.tsv')) as f:
        for line in f:
            c, acc = line.split()
            out[acc] = c[3:] if c.startswith('chr') else c
    return out
