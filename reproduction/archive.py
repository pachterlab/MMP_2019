"""Verify all 25 open TCGA archives. Download absent inputs with --fetch."""
import csv
import hashlib
from pathlib import Path
import sys
from inputs import ROOT, fetch


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for part in iter(lambda: handle.read(2**20), b''):
            h.update(part)
    return h.hexdigest()


def verify():
    with (ROOT / 'checks/firehose.csv').open() as manifest:
        rows = list(csv.DictReader(manifest))
    if len(set(row['file'] for row in rows)) != 25:
        raise ValueError('Expected 25 archives in the manifest')
    (ROOT / 'build').mkdir(exist_ok=True)
    for row in rows:
        path = ROOT / row['file']
        if path.parent != ROOT / 'build' or not row['url'].startswith(
                'https://gdac.broadinstitute.org/runs/stddata__2016_01_28/'):
            raise ValueError('Unexpected Firehose path or URL')
        candidate = path
        if not path.exists() and '--fetch' in sys.argv:
            candidate = path.with_suffix('.part')
            fetch(row['url'], candidate)
        if candidate.stat().st_size != int(row['bytes']) or digest(candidate) != row['sha256']:
            raise ValueError('Archive size or checksum differs for ' + path.name)
        if candidate != path:
            candidate.replace(path)
    print('Verified all 25 Firehose archives.')


if __name__ == '__main__':
    verify()
