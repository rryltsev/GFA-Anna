"""Check composition-level exclusions for the original open Ruschel supplement."""
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from collections import Counter
from pathlib import Path
import re, json
with ZipFile('PS23_mmc1.docx') as z:
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    doc=ET.fromstring(z.read('word/document.xml'))
    tbl=list(doc.iter(w+'tbl'))[1]
    row=list(tbl.iter(w+'tr'))[1]
    data=[[''.join(c.text or '' for c in p.iter(w+'t')) for p in cell.iter(w+'p')] for cell in row.iter(w+'tc')]
assert len(data)==8 and set(map(len,data))=={20}
rows=[r for r in zip(*data) if r[0]]
assert len(rows)==len({r[0] for r in rows})==18
assert set('-'.join(sorted(set(re.findall('[A-Z][a-z]?',r[0])))) for r in rows)=={'Nb-Ni-P'}
assert 'Nb-Ni-P' in Path('../../../round8/mining/excluded.txt').read_text(encoding='utf-8-sig').splitlines()
summary={'asset':'PS23_mmc1.docx','locator':'Table SI1','system':'Nb-Ni-P','n':len(rows),'dc_counts_mm':dict(Counter(r[-1] for r in rows)),'status':'excluded round8, never in reserve'}
Path('si_control.json').write_text(json.dumps(summary,indent=1),encoding='utf-8')
print(summary)
