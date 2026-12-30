"""Restore GFA-Anna data with SHA-256 checks. Python 3.11+, no external packages."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import tempfile
from urllib.request import Request, urlopen
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
RELEASE = json.loads((DATA / 'release.json').read_bytes())
URL = 'https://github.com/rryltsev/GFA-Anna/releases/download/' + RELEASE['tag'] + '/'
ASSETS = {Path(row['name']).stem: row for row in RELEASE['assets']}


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def valid(path, size, checksum):
    return path.is_file() and path.stat().st_size == size and digest(path) == checksum


def target(folder, member):
    p = PurePosixPath(member)
    if (p.is_absolute() or ':' in member or '\\' in member or '..' in p.parts
            or any(k.lower() == '.git' for k in p.parts)
            or not p.parts or p.parts[0] not in ('MD', 'GFA', 'manuscript')):
        raise ValueError(f'Invalid path in archive: {member!r}')
    dest = folder / p
    if dest.resolve() != dest or not dest.resolve().is_relative_to(folder):
        raise ValueError(f'Unexpected link in path: {dest}')
    return dest


def fetch(row, cache, offline):
    name = row['name']
    path = cache / name
    if path.is_file():
        if valid(path, row['size'], row['sha256']):
            return path
        raise ValueError(f'Incorrect cached file: {path}')
    if offline:
        raise FileNotFoundError(path)
    print('Downloading', name, flush=True)
    cache.mkdir(exist_ok=True, parents=True)
    request = Request(URL + name, headers={'User-Agent': 'GFA-Anna/1.0'})
    with tempfile.TemporaryDirectory(dir=cache) as d:
        temp = Path(d) / name
        with urlopen(request, timeout=300) as source, temp.open('wb') as sink:
            shutil.copyfileobj(source, sink, 2**20)
        if not valid(temp, row['size'], row['sha256']):
            raise ValueError(f'Unexpected size or checksum: {name}')
        temp.replace(path)
    return path


def restore(row, folder, cache, offline=False, check=False):
    missing = []
    for member, (size, checksum) in row['files'].items():
        path = target(folder, member)
        if not path.exists():
            missing.append(member)
        elif not valid(path, size, checksum):
            raise ValueError(f'Existing file differs. No overwrite: {path}')
    if missing and check:
        raise FileNotFoundError(f'{len(missing)} missing files, first: {missing[0]}')
    if missing:
        archive = fetch(row, cache, offline)
        with ZipFile(archive) as z:
            if sorted(z.namelist()) != sorted(row['files']):
                raise ValueError('Archive inventory differs from data/release.json')
            for member in missing:
                path = target(folder, member)
                path.parent.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory(dir=path.parent) as d:
                    temp = Path(d) / 'content'
                    with z.open(member) as src, temp.open('wb') as dst:
                        shutil.copyfileobj(src, dst, 2**20)
                    if not valid(temp, *row['files'][member]):
                        raise ValueError(f'Incorrect file: {member}')
                    if path.exists():
                        raise FileExistsError(path)
                    temp.rename(path)
    print('OK', row['name'], len(row['files']), 'files', flush=True)


def workspace(archive, folder):
    """Create a new, Git-free copy with original local inputs. Never overlay the clone."""
    info = json.loads((DATA / 'external.json').read_bytes())
    if folder.exists() or folder.is_relative_to(ROOT):
        raise ValueError('Choose a NEW directory outside the repository')
    if not valid(archive, info['size'], info['sha256']):
        raise ValueError('External archive checksum or size mismatch')
    folder.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        staging = Path(tmp).resolve()
        with ZipFile(archive) as z:
            if len(z.namelist()) != info['count'] or len(set(z.namelist())) != info['count']:
                raise ValueError('Invalid external inventory')
            local = set(z.namelist())
            # Only the published snapshot and the exact approved external files are copied.
            wanted = [line.split('  ', 1)[1] for line in
                      (DATA / 'snapshot.sha256').read_text('utf8').splitlines()]
            for row in ASSETS.values():
                for name, value in row['files'].items():
                    if not valid(ROOT / name, *value):
                        raise ValueError('First run: python tools/restore.py all')
                    wanted.append(name)
            for name in wanted:
                if name in local:
                    continue
                dest = staging / name
                if not dest.resolve().is_relative_to(staging) or '.git' in dest.parts:
                    raise ValueError(name)
                source = ROOT / name
                if not source.resolve().is_relative_to(ROOT):
                    raise ValueError(name)
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, dest)
            for name in z.namelist():
                dest = target(staging, name)
                dest.parent.mkdir(parents=True, exist_ok=True)
                with z.open(name) as src, dest.open('xb') as out:
                    shutil.copyfileobj(src, out, 2**20)
        # Use a subdirectory for the move so TemporaryDirectory still owns its root.
        folder.mkdir()
        for child in staging.iterdir():
            child.rename(folder / child.name)
    print('Local research workspace:', folder)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('group', nargs='?', default='list',
                    choices=['list', 'all', 'md', 'gfa', *ASSETS])
    ap.add_argument('--cache', type=Path, default=ROOT / '.downloads')
    ap.add_argument('--offline', action='store_true', help='Use existing local ZIPs only')
    ap.add_argument('--check', action='store_true', help='Check extracted data, no changes')
    ap.add_argument('--external', type=Path, help='Local, unpublished research supplement')
    ap.add_argument('--workspace', type=Path, help='New directory outside the clone')
    args = ap.parse_args()
    if args.external or args.workspace:
        if not (args.external and args.workspace and args.group == 'list' and not args.check):
            ap.error('Use --external FILE --workspace NEW_DIRECTORY without a group')
        return workspace(args.external.resolve(), args.workspace.resolve())
    if args.group == 'list':
        for name, row in ASSETS.items():
            print(f"{name:12} {row['size']/1e6:7.1f} MB   {len(row['files']):4} files")
        return
    for name, row in ASSETS.items():
        if args.group in ('all', name, name.split('-')[0].lower()):
            restore(row, ROOT, args.cache.resolve(), args.offline, args.check)


if __name__ == '__main__':
    main()
