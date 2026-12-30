"""Validate selected PDF transcription and link the source examples to the supplement."""
import ast
import csv
import hashlib
import json
from pathlib import Path

here=Path(__file__).parent
root=here/'vlm'
m=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
pdf=root/m['file']
assert hashlib.sha256(pdf.read_bytes()).hexdigest()==m['sha256']
doc=(root/m['source_markdown']).read_text(encoding='utf-8')
blocks=[json.loads(s) for s in (root/m['blocks']).read_text(encoding='utf-8').splitlines()]
ids={b['id']:b for b in blocks}
assert len(ids)==len(blocks)
assert sorted({b['page'] for b in blocks})==m['processed_pages']==m['requested_pages']==list(range(1,m['pages']+1))
for p in m['processed_pages']:
    assert (root/'render'/f'p-{p}.png').is_file()
    seq=[b['order'] for b in blocks if b['page']==p]
    assert seq==list(range(1,len(seq)+1))
for b in blocks:
    assert b['id'] in doc and b['content'] in doc
    if 'asset' in b:
        assert (root/b['asset']).is_file() and b['asset'] in doc
    if 'caption_id' in b:
        c=ids[b['caption_id']]
        assert c['type']=='caption' and c['page']==b['page']
src=ast.parse((here/'zhang.py').read_text(encoding='utf-8'))
grid=next(t.value.func.value.value for t in src.body if isinstance(t,ast.Assign) and getattr(t.targets[0],'id',None)=='ELEMENTS')
assert grid.split()==ids['p002-b004']['content'].split() and len(set(grid.split()))==100
supplement=pdf.with_name('1-s2.0-S0022309322004422-mmc1.csv')
assert hashlib.sha256(supplement.read_bytes()).hexdigest()=='061912f43c30ea732e53ea0985c80493b32be6a540c33a0353918fd0afb412d7'
with supplement.open(encoding='utf-8-sig',newline='') as fh:
    data=list(csv.DictReader(fh))
assert len(data)==1888
for i,formula,mm in [(1665,'Zr41.2Ti13.8Cu12.5Ni10Be22.5',50),(1744,'Zr50Cu40Al10',22)]:
    assert formula in ids['p004-b003']['content']
    assert data[i-1]['formula']==formula and float(data[i-1]['Dmax(mm)'])==mm
print('PASS',len(ids),'blocks,',m['pages'],'pages, 100 symbols. SHA-256',m['sha256'])
