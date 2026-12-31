"""Index primary-cell and tissue peak counts from FANTOM5 hg38_v7.

FANTOM5 © RIKEN licensed under CC Attribution 4.0 International.
See docs/human-work/cage-counts.md for interpretation and source selection.
"""

import argparse
import csv
import gzip
import hashlib
import re
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

DATA = Path(__file__).resolve().parents[1] / 'docs' / 'human-work'
SHARDS = ('a', 'b', 'c', 'd')
SHARD_OF = {f'chr{i}': 'a' for i in range(1, 5)}
SHARD_OF.update({f'chr{i}': 'b' for i in range(5, 10)})
SHARD_OF.update({f'chr{i}': 'c' for i in range(10, 16)})
SHARD_OF.update({f'chr{i}': 'd' for i in (16, 17, 18, 19, 20, 21, 22, 'X', 'Y', 'M')})


def build(matrix, output, libraries, loci):
    """Preserve exact integer counts in source order, keyed by peak and library."""
    if not libraries or len(libraries) != len(set(libraries)):
        raise ValueError('Missing or duplicate selected libraries')
    with ExitStack() as files:
        src = files.enter_context(gzip.open(matrix, 'rb'))
        header = next(row for row in src if not row.startswith(b'#')).rstrip().split(b'\t')
        if header[0] != b'00Annotation' or len(header) != 1830:
            raise ValueError('Expected phase 1+2 count matrix')
        cols = {}
        for i, field in enumerate(header[1:], 1):
            key, = re.findall(r'\.(CNhs\d+)\.', field.decode())
            if key in cols:
                raise ValueError(f'Duplicate library {key}')
            cols[key] = i
        idx = [cols[k] for k in libraries]
        mapped = next(src).rstrip().split(b'\t')
        if mapped[0] != b'01STAT:MAPPED' or len(mapped) != len(header):
            raise ValueError('Missing library depth')
        totals = {k: int(mapped[cols[k]]) for k in libraries}

        outs = {}
        for shard in SHARDS:
            raw = files.enter_context((output / f'cage-counts-{shard}.tsv.gz').open('wb'))
            gz = files.enter_context(gzip.GzipFile(filename='', mode='wb', compresslevel=5,
                                                    fileobj=raw, mtime=0))
            gz.write(('tss_id\t' + '\t'.join(libraries) + '\n').encode())
            outs[shard] = gz
        seen = set()
        counts = Counter()
        for line in src:
            fields = line.rstrip(b'\r\n').split(b'\t')
            peak = fields[0].rsplit(b';', 1)[-1].decode()
            if len(fields) != len(header) or peak in seen or peak not in loci:
                raise ValueError(f'Unexpected matrix row {peak}')
            seen.add(peak)
            vals = [fields[i] for i in idx]
            if not all(map(bytes.isdigit, vals)):
                raise ValueError(f'Missing or malformed count at {peak}')
            shard = SHARD_OF[loci[peak]]
            counts[shard] += 1
            outs[shard].write(peak.encode() + b'\t' + b'\t'.join(vals) + b'\n')
        if len(seen) != len(loci):
            raise ValueError(f'Missing peaks {len(loci) - len(seen)}')
    return totals, counts


def main(source_dir):
    with (DATA / 'promoters-sources.tsv').open() as f:
        source, = (r for r in csv.DictReader(f, delimiter='\t') if r['role'] == 'counts')
    matrix = source_dir / source['url'].split('/')[-1]
    with matrix.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != source['sha256']:
            raise ValueError('Unexpected FANTOM5 count matrix digest')
    with (DATA / 'cage-samples.tsv').open() as f:
        libs = [r['library_id'] for r in csv.DictReader(f, delimiter='\t') if r['selected'] == '1']
    with gzip.open(DATA / 'promoters.tsv.gz', 'rt') as f:
        loci = {r['tss_id']: r['chrom'] for r in csv.DictReader(f, delimiter='\t')}
    with TemporaryDirectory(dir=DATA) as tmp:
        depth, sizes = build(matrix, Path(tmp), libs, loci)
        with (Path(tmp) / 'cage-counts-depth.tsv').open('w') as f:
            out = csv.writer(f, delimiter='\t', lineterminator='\n')
            out.writerow(['library_id', 'mapped'])
            out.writerows(depth.items())
        for path in Path(tmp).iterdir():
            path.replace(DATA / path.name)
    print(len(libs), 'libraries', len(loci), 'peaks', dict(sizes))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source_dir', type=Path)
    main(cli.parse_args().source_dir)
