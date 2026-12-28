"""Fetch the exact upstream sources, archived splits and ancillary inputs into sources/."""
from pathlib import Path
from hashlib import sha256
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / 'sources'
PIN = '1fbfbe1c4ce664178af3471b9d4b2c8c86f8480b'
TCGA = '56260a9a42884c2884a7dfd0716d36d9cb872127'
FILES = {
    'gold_gbm.xlsx': 'https://ars.els-cdn.com/content/image/1-s2.0-S0092867413012087-mmc7.xlsx',
    'gold_luad.xlsx': 'https://pmc-oa-opendata.s3.amazonaws.com/PMC4231481.1/NIHMS629713-supplement-Supllementary_information_2.xlsx',
    'TCGA2STAT/data/geneinfo.rda': 'https://raw.githubusercontent.com/cran/TCGA2STAT/' + TCGA + '/data/geneinfo.rda',
}


def fetch(url, path):
    subprocess.run(['curl', '-L', '--fail', '--retry', '2', '-o', str(path), url], check=True)


def ensure_inputs():
    SOURCES.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=SOURCES) as tmp:
        tmp = Path(tmp)
        archive = None
        try:
            for line in (ROOT / 'reproduction/sources.sha256').read_text().splitlines():
                expected, name = line.split(' ', 1)
                dest = SOURCES / name
                item = tmp / 'input'
                if not dest.exists():
                    if name.startswith('revision/'):
                        if archive is None:
                            fetch('https://codeload.github.com/srmcc/survival_factor_model/zip/' + PIN,
                                  tmp / 'revision.zip')
                            archive = zipfile.ZipFile(tmp / 'revision.zip')
                        member = 'survival_factor_model-' + PIN + '/' + name.split('/', 1)[1]
                        with archive.open(member) as source, item.open('wb') as handle:
                            shutil.copyfileobj(source, handle)
                    elif name == 'indexing019.py':
                        fetch('https://files.pythonhosted.org/packages/source/p/pandas/pandas-0.19.2.tar.gz',
                              tmp / 'pandas.tar.gz')
                        with tarfile.open(tmp / 'pandas.tar.gz') as tar:
                            item.write_bytes(tar.extractfile('pandas-0.19.2/pandas/core/indexing.py').read())
                    else:
                        fetch(FILES[name], item)
                candidate = dest if dest.exists() else item
                if sha256(candidate.read_bytes()).hexdigest() != expected:
                    raise ValueError('Unexpected SHA-256 for ' + name)
                if candidate == item:
                    dest.parent.mkdir(exist_ok=True, parents=True)
                    item.replace(dest)
        finally:
            if archive:
                archive.close()


if __name__ == '__main__':
    ensure_inputs()
    print('Verified the upstream revision, split files and ancillary sources.')
    if '--legacy' in sys.argv:
        # Assemble a disposable patched tree with the original split files, outside Git.
        target = ROOT / 'build/legacy'
        shutil.copytree(SOURCES / 'revision', target)
        shutil.copytree(ROOT / 'software', target, dirs_exist_ok=True)
        print('Prepared', target)
