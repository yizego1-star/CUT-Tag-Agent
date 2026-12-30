"""Build the two public hg38 reference files shipped with the matched comparison.

Requires pyBigWig at build time only. No patient or study inputs are used.
"""

import argparse
import gzip
import hashlib
import re
import shutil
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path

SOURCES = {
    'hg38-blacklist.v2.bed.gz': (
        'https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz',
        'c92e763af17271446194991e71917ac220593a5a3d40a06667be24178ef08cf2',
    ),
    'ccre.bb': (
        'https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode3/ccre/encodeCcreCombined.bb',
        '42a9cf761ed87e2ce7b26d60a84b9b623848a2a8c2de9c84c246eb4c6d38417c',
    ),
}
ENHANCERS = 'hg38-encode3-els.bed.gz'


def build(work, dest):
    import pyBigWig

    dest.mkdir(parents=True, exist_ok=True)
    for name, (url, expected) in SOURCES.items():
        path = work / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=90) as stream, path.open('xb') as file:
                shutil.copyfileobj(stream, file)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Public reference version mismatch: {name}')
    shutil.copyfile(work / 'hg38-blacklist.v2.bed.gz', dest / 'hg38-blacklist.v2.bed.gz')
    counts = Counter()
    with pyBigWig.open(str(work / 'ccre.bb')) as table, (dest / ENHANCERS).open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=6) as out:
            for chrom, length in sorted(table.chroms().items()):
                if not re.fullmatch(r'chr([1-9]|1[0-9]|2[0-2]|X|Y)', chrom):
                    continue
                for start, end, value in table.entries(chrom, 0, length) or ():
                    fields = value.split('\t')
                    kind, accession = fields[7], fields[0]
                    if kind not in ('pELS', 'dELS'):
                        continue
                    if not 0 <= start < end <= length or not re.fullmatch('EH38E[0-9]+', accession):
                        raise ValueError('Invalid ENCODE cCRE interval')
                    counts[kind] += 1
                    out.write(f'{chrom}\t{start}\t{end}\t{accession}\t{kind}\n'.encode('ascii'))
    print(counts)
    for name in ('hg38-blacklist.v2.bed.gz', ENHANCERS):
        with gzip.open(dest / name, 'rb') as stream:
            print(name, hashlib.sha256(stream.read()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path)
    parser.add_argument(
        '--destination', type=Path, default=Path(__file__).resolve().parents[1] / 'cuttag_web' / 'references'
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        build(args.source or Path(work), args.destination)
