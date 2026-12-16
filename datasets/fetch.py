"""Fetch pinned research inputs only on request; never run bundled code."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
RAW = HERE / 'raw'


def check(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'SHA-256 mismatch for {path.name}; review upstream version')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--offline', action='store_true', help='verify only')
    args = parser.parse_args()
    RAW.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=RAW) as work:
        for name, item in json.loads((HERE / 'sources.json').read_text()).items():
            target = RAW / name
            if not args.offline and not target.exists():
                tmp = Path(work) / name
                subprocess.run(['curl', '--proto', '=https', '-fsSL', '--retry', '2',
                                '--max-time', '180', '--max-filesize', '30000000',
                                '-o', tmp, item['url']], check=True)
                check(tmp, item['sha256'])
                tmp.replace(target)
            check(target, item['sha256'])
            print('verified', name)
        fit = RAW / 'E3.dat'
        digest = '66fcca0cbe09509e898dfbd4785d7f20625086adbfb710d6e3e198517322e1b4'
        if not args.offline and not fit.exists():
            with zipfile.ZipFile(RAW / 'jp4018579_si_001.zip') as z:
                tmp = Path(work) / fit.name
                tmp.write_bytes(z.read(fit.name))
                check(tmp, digest)
                tmp.replace(fit)
        check(fit, digest)
        print('verified', fit.name)


if __name__ == '__main__':
    main()
