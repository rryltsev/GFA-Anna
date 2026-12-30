"""Index explicit ternary formula strings in HTML tables. A discovery aid only."""
from pathlib import Path
import re, html, json
def trim(s):
    return ' '.join(html.unescape(re.sub(r'<[^>]+>','',s)).split())
result={}
for f in sorted(Path(__file__).resolve().parent.glob('US*.html')):
    text=f.read_text('utf-8')
    tables=re.findall(r'<table\b[^>]*>(.*?)</table>',text,re.S)
    fam={}
    for tbl in tables:
        for formula in re.findall(r'\b(?:[A-Z][a-z]?\d+(?:\.\d+)?){3}\b',trim(tbl)):
            el=sorted(re.findall(r'[A-Z][a-z]?',formula))
            if len(set(el))==3 and abs(sum(map(float,re.findall(r'\d+(?:\.\d+)?',formula)))-100)<.25:
                fam.setdefault('-'.join(el),set()).add(formula)
    print(f.name,{s:len(t) for s,t in fam.items()})
    result[f.name]={s:sorted(t) for s,t in fam.items()}
Path(__file__).with_name('patent_scan.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
