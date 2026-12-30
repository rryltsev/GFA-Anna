"""Read-only verification after the initial registration of night wave 01."""
from pathlib import Path
from datetime import datetime,timezone
from hashlib import sha256
import sys,re,json
r=Path('round9');dest=r/'wave01.json'
def digest(f):return sha256(Path(f).read_bytes()).hexdigest()
def checks():
    for name in [r/'План_12ч.md',r/'Этап_01.md',r/'catalog/README.md',Path('literature_request/Очередь_09.md'),r/'Журнал.md']:
        for x in re.findall(r'\]\(([^)]+)\)',name.read_text(encoding='utf-8-sig')):
            if x.startswith(('https:','http:')):continue
            path=name.parent/x.strip('<>').split('#')[0]
            assert path.is_file() and path.stat().st_size,(name,x)
    for sub in ('light','transition'):
        root=r/sub
        m=json.loads((root/'extraction.json').read_text(encoding='utf8'))
        for obj in m.get('documents',[m]):
            assert digest(root/obj['filename'])==obj['sha256']
        for line in (root/'blocks.jsonl').read_text(encoding='utf-8-sig').splitlines():
            if line.strip():json.loads(line)
    if '--record' in sys.argv:
        assert not dest.exists()
        files=[p for p in r.rglob('*') if p.is_file() and p.stat().st_size and '__pycache__' not in p.parts and p.name not in ['Журнал.md','queue.py','access.jsonl','README.md']]
        files.append(r/'catalog/README.md')
        src=[p for p in Path('literature_request').glob('*_09.*')]
        copies=r/'queue_wave01';copies.mkdir(exist_ok=True)
        for p in src:
            place=copies/p.name
            place.write_bytes(p.read_bytes())
            files.append(place)
        summary=dict(utc=datetime.now(timezone.utc).isoformat(),initial=9,goal=15,added=0,reserve=dict(exact=7,bounds=7,size_only=3),new_DOI=9,full_added=0,
                     phases=dict(structural_coords=4,subsets=16,range_checks=80),
                     sha256={f.as_posix():digest(f) for f in sorted(files)})
        dest.write_text(json.dumps(summary,ensure_ascii=False,indent=1),encoding='utf8')
    hashes=json.loads(dest.read_text(encoding='utf8'))['sha256']
    for f,v in hashes.items():assert digest(f)==v,f
    print('OK, first snapshot:',len(hashes),'files')
if __name__=='__main__':checks()
