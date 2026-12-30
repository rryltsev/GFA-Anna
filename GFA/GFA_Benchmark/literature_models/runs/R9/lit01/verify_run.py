"""Independent standard library verification. Pass the run directory."""
from pathlib import Path
import sys,hashlib
out=Path(sys.argv[1]).resolve()
items=(out/'manifest.sha256').read_text(encoding='utf8').splitlines()
for item in items:
    digest,rel=item.split('  ',1)
    f=(out/rel).resolve()
    if not f.is_relative_to(out) or not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=digest:
        raise SystemExit('Mismatch '+rel)
print('SHA256 OK',len(items),'files')
