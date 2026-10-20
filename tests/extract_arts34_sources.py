"""Extract the pinned TOR archive locally, rejecting links and path escapes."""
import json
import tarfile
from pathlib import Path
from fetch_arts34_sources import DEST, FILES, digest

source = DEST / 'SSD.tar.gz'
assert source.stat().st_size == FILES[0][2] and digest(source) == FILES[0][3]
target = DEST / 'raw'
target.mkdir(exist_ok=True)
assert not any(target.iterdir()), 'Preserve existing extracted source'
count = 0
with tarfile.open(source, 'r|gz') as archive:
    for member in archive:
        path = target / member.name
        assert path.resolve() == target.resolve() or target.resolve() in path.resolve().parents, member.name
        assert member.isfile() or member.isdir(), member.name
        archive.extract(member, target)
        count += 1
(DEST / 'extraction.json').write_text(json.dumps(dict(files=count, archive_md5=FILES[0][3])))
print(f'H34_EXTRACT_ASSERT_PASS members={count} links=0 source_md5=verified', flush=True)
