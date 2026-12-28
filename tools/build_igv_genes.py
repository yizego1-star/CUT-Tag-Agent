"""Build the offline hg38 BED12 from UCSC's public NCBI RefSeq tables.

Inputs: ncbiRefSeqSelect.txt.gz and (optionally) ncbiRefSeq.txt.gz from
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/
UCSC hg38, NCBI GCF_000001405.40-RS_2025_08. Only primary chromosomes, no sequences.
Building the full track requires pysam. The workbench itself needs only the resulting files.
"""
import gzip
import hashlib
import re
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

DIGEST = 'c57ad06a75bf02c48a69ea233fa814e9f7d653b9b586d7f81435729cc1f49828'
ALL_DIGEST = '7d87cce75dbc8276f7f8f199d6851e831a2d7060895145cfcef3ca333eb1e611'


def records_for(source, digest):
    if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError('Expected the checked hg38 RefSeq snapshot.')
    records = []
    with gzip.open(source, 'rt', encoding='ascii') as stream:
        for line in stream:
            fields = line.rstrip().split('\t')
            chrom, strand = fields[2:4]
            if not re.fullmatch(r'chr([1-9]|1[0-9]|2[0-2]|X|Y|M)', chrom):
                continue
            start, end, cds, stop, count = map(int, fields[4:9])
            left, right = ([int(v) for v in part.rstrip(',').split(',')] for part in fields[9:11])
            if not (len(left) == len(right) == count and left[0] == start and right[-1] == end
                    and all(a < b for a, b in zip(left, right)) and strand in ('+', '-')
                    and re.fullmatch(r'[A-Za-z0-9_.-]+', fields[12])):
                raise ValueError(f'Unexpected transcript {fields[1]}')
            sizes = ','.join(str(b - a) for a, b in zip(left, right))
            offsets = ','.join(str(a - start) for a in left)
            records.append((chrom, start, end, fields[12], 0, strand, cds, stop, 0, count, sizes, offsets))
    return sorted(records)


def build(source, destination):
    records = records_for(source, DIGEST)
    text = ''.join('\t'.join(map(str, record)) + '\n' for record in records)
    destination.write_bytes(gzip.compress(text.encode('ascii'), mtime=0))
    print(f'{len(records)} transcripts, {destination.stat().st_size} bytes')


def build_all(source, folder):
    import pysam
    records = records_for(source, ALL_DIGEST)
    loci = defaultdict(list)
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / 'hg38-refseq-all.bed'
        with path.open('w', encoding='ascii', newline='\n') as out:
            for record in records:
                chrom, start, end, symbol = record[:4]
                out.write('\t'.join(map(str, record)) + '\n')
                hits = loci[symbol, chrom]
                if hits and start <= hits[-1][1]:
                    hits[-1][1] = max(hits[-1][1], end)
                else:
                    hits.append([start, end])
        packed = Path(pysam.tabix_index(str(path), preset='bed'))
        with pysam.TabixFile(str(packed)) as tabix:
            if sum(1 for _ in tabix.fetch()) != len(records):
                raise ValueError('Tabix verification failed.')
        for artifact in (packed, packed.with_suffix('.gz.tbi')):
            (folder / artifact.name).write_bytes(artifact.read_bytes())
    index = ''.join(f'{chrom}\t{start}\t{end}\t{symbol}\n'
                    for (symbol, chrom), ranges in sorted(loci.items()) for start, end in ranges)
    (folder / 'hg38-refseq-loci.tsv.gz').write_bytes(gzip.compress(index.encode('ascii'), mtime=0))
    print(f'{len(records)} transcripts, {len({symbol for symbol, chrom in loci})} symbols')


if __name__ == '__main__':
    output = Path(__file__).resolve().parents[1] / 'cuttag_web'
    build(Path(sys.argv[1]), output / 'hg38-refseq-select.bed.gz')
    if len(sys.argv) == 3:
        build_all(Path(sys.argv[2]), output)
