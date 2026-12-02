#!/usr/bin/env python3
"""Build a source-and-data release, with checksums, from VERSION.md."""
import hashlib
import re
import shutil
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXCLUDED = {'.git', 'dist', '__pycache__', '.venv', 'venv', '.pytest_cache', '.mypy_cache'}


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            result.update(chunk)
    return result.hexdigest()


def main():
    match = re.search(r'^\*\*(\d+\.\d+\.\d+)\*\*$',
                      (ROOT/'VERSION.md').read_text(), re.MULTILINE)
    if not match:
        raise SystemExit('VERSION.md must contain a bold MAJOR.MINOR.PATCH version.')
    version = match.group(1)
    name = f'galaxy-correlation-{version}'
    dist = ROOT/'dist'
    target = dist/name
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True)
    sources = sorted(p for p in ROOT.rglob('*') if p.is_file()
                     and not any(part in EXCLUDED for part in p.relative_to(ROOT).parts)
                     and p.name != '.DS_Store'
                     and p.suffix not in {'.pyc', '.pyo'}
                     and not p.name.endswith('.normalization.tmp'))
    entries = []
    for source in sources:
        relative = source.relative_to(ROOT)
        destination = target/relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        entries.append(f'{digest(destination)}  {relative.as_posix()}\n')
    (target/'CHECKSUMS.sha256').write_text(''.join(entries))
    archive = dist/f'{name}.zip'
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as output:
        for path in sorted(target.rglob('*')):
            if path.is_file():
                output.write(path, arcname=path.relative_to(dist))
    (dist/f'{name}.zip.sha256').write_text(f'{digest(archive)}  {archive.name}\n')
    print(f'Version: {version}')
    print(f'Packaged {len(sources)} files plus CHECKSUMS.sha256')
    print(f'Release folder: {target}')
    print(f'Archive: {archive} ({archive.stat().st_size/1024**2:.2f} MiB)')


if __name__ == '__main__':
    main()
