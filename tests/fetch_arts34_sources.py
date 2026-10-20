"""Fetch the pinned official TOR database and matching MATLAB interface only."""
import concurrent.futures
import hashlib
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'data' / 'arts34_sources_v1'
FILES = [
    (4646605, 'SSD.tar.gz', 4210887085, '648deab289265c4c4fc74bdc9d32bc12'),
    (4646606, 'DataInterfaces.tar.gz', 2996600, '0088c403394ca00bac545356607bd7bb'),
    (4646606, 'LICENCE.txt', 935, '20dab72c1904a8ea3a620660780adffb'),
]


def digest(path):
    h = hashlib.md5()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def fetch(item):
    record, name, size, checksum = item
    target = DEST / name
    if target.exists():
        assert target.stat().st_size == size and digest(target) == checksum, name
        return name
    partial = DEST / (name + '.part')
    url = f'https://zenodo.org/api/records/{record}/files/{name}/content'
    start = time.monotonic()
    for attempt in range(2):
        offset = partial.stat().st_size if partial.exists() else 0
        req = urllib.request.Request(url, headers={'Range': f'bytes={offset}-'} if offset else {})
        try:
            with urllib.request.urlopen(req, timeout=40) as response:
                if offset and response.status != 206:
                    raise RuntimeError(f'{name}: server rejected resume; preserve {partial}')
                with partial.open('ab' if offset else 'xb') as out:
                    total = offset
                    last = time.monotonic()
                    while True:
                        block = response.read(1024 * 1024)
                        if not block:
                            break
                        out.write(block)
                        total += len(block)
                        if time.monotonic() - last >= 30:
                            print(f'SOURCE_PROGRESS file={name} bytes={total}/{size} elapsed_s={time.monotonic()-start:.0f}', flush=True)
                            last = time.monotonic()
            assert partial.stat().st_size == size, f'{name}: incomplete download'
            assert digest(partial) == checksum, f'{name}: MD5 mismatch'
            partial.rename(target)
            print(f'SOURCE_FILE_ASSERT_PASS file={name} size={size} md5={checksum}', flush=True)
            return name
        except (OSError, RuntimeError) as exc:
            print(f'SOURCE_FETCH_ERROR file={name} attempt={attempt+1} error={exc}', flush=True)
            if attempt == 1:
                raise



def fetch_ssd(item):
    record, name, size, checksum = item
    target = DEST / name
    if target.exists():
        assert target.stat().st_size == size and digest(target) == checksum
        return name
    parts = DEST / 'ssd_parts'
    parts.mkdir(exist_ok=True)
    prefix = DEST / (name + '.part')
    width = (size + 7) // 8
    if prefix.exists():
        assert prefix.stat().st_size < width
        assert not (parts / '0').exists()
        prefix.rename(parts / '0')

    def get_part(i):
        path = parts / str(i)
        lo, hi = i * width, min(size, (i + 1) * width) - 1
        offset = path.stat().st_size if path.exists() else 0
        assert offset <= hi - lo + 1
        if offset == hi - lo + 1:
            return path
        url = f'https://zenodo.org/api/records/{record}/files/{name}/content'
        for attempt in range(2):
            offset = path.stat().st_size if path.exists() else 0
            req = urllib.request.Request(url, headers={'Range': f'bytes={lo+offset}-{hi}'})
            try:
                with urllib.request.urlopen(req, timeout=40) as response:
                    expected = f'bytes {lo+offset}-{hi}/{size}'
                    assert response.status == 206 and response.headers.get('Content-Range') == expected, response.headers
                    with path.open('ab') as out:
                        while True:
                            block = response.read(1024 * 1024)
                            if not block:
                                break
                            out.write(block)
                assert path.stat().st_size == hi - lo + 1
                return path
            except OSError as exc:
                print(f'SOURCE_RANGE_ERROR part={i} attempt={attempt+1} error={exc}', flush=True)
                if attempt == 1:
                    raise

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        jobs = [pool.submit(get_part, i) for i in range(8)]
        while not all(j.done() for j in jobs):
            done = sum(f.stat().st_size for f in parts.iterdir())
            print(f'SOURCE_PROGRESS parallel_ranges=8 bytes={done}/{size}', flush=True)
            concurrent.futures.wait(jobs, timeout=30)
        paths = [j.result() for j in jobs]
    h = hashlib.md5()
    with prefix.open('xb') as out:
        for path in paths:
            with path.open('rb') as f:
                for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
                    h.update(block)
                    out.write(block)
    assert prefix.stat().st_size == size and h.hexdigest() == checksum, 'Official SSD MD5 mismatch'
    prefix.rename(target)
    print(f'SOURCE_FILE_ASSERT_PASS file={name} size={size} md5={checksum}', flush=True)
    return name


def main():
    DEST.mkdir(exist_ok=True)
    completed = [fetch(f) for f in FILES[1:]]
    completed.insert(0, fetch_ssd(FILES[0]))
    report = {'version': '1.1.0', 'files': [dict(record=r, name=n, size=s, md5=h) for r,n,s,h in FILES],
              'project': str(ROOT), 'downloaded': completed}
    manifest = DEST / 'download_manifest.json'
    if not manifest.exists():
        manifest.write_text(json.dumps(report, indent=2))
    print('SOURCE_DOWNLOAD_ASSERT_PASS TOR_only=1 other_projects_written=0', flush=True)


if __name__ == '__main__':
    main()
