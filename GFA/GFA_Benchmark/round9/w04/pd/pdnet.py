"""Local catalogue of public patent sources. No file is transmitted."""
from pathlib import Path as P
from html import unescape
import json, csv, re
from collections import Counter, defaultdict
from functools import lru_cache
import unicodedata

def text(s):
    return ' '.join(unicodedata.normalize('NFKC',unescape(re.sub(r'<[^>]*>',' ',s))).split())
def table(path,header,rows):
    with open(path,'w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)
def description(s):
    a=s.rfind('<section itemprop="description"')
    b=s.rfind('<section itemprop="claims"')
    return s[max(0,a):b if b>a else None]

def title(s):
    m=re.search(r'<title>(.+?)</title>',s,re.S|re.I)
    return text(m[1]).split(' - Google Patents')[0] if m else 'no title'

def refs(s):
    for row in re.findall('<tr [^>]*>(.*?)</tr>',s,flags=re.S):
        m=re.search('<td itemprop="title"[^>]*>(.*?)</td>',row,flags=re.S)
        n=re.search('itemprop="publicationNumber"[^>]*>([A-Z]+[0-9]+[A-Z][0-9]?)<',row)
        if m and n:yield n[1],text(m[1])
pdpat=re.compile(r'palladium|钯|鈀|パラジウム|팔라듐|(?<![a-z])Pd(?=[\-\s\),、,0-9系基]|$)',re.I)
def paths():
    for d in ['expansion','round3','round4','round5','round6','round7','round8','round9']:
        for f in (P('../../..')/d).rglob('*.html'):
            if d=='round9' and any(re.fullmatch('w[0-9]+',s) and int(s[1:])>=4 for s in f.parts):continue
            if re.fullmatch(r'[A-Z]{2,4}\d+[A-Z]\d?',f.stem):
                yield f
    yield from [p for p in P('.').glob('*.html') if re.fullmatch(r'[A-Z]{2,4}\d+[A-Z]\d?',p.stem)]
def run():
    seen=set()
    records=[]
    net={}
    for f in paths():
        if f.stem in seen:continue
        t=f.read_text(encoding='utf8',errors='ignore')
        ttl=title(t)
        if ttl=='no title':continue
        seen.add(f.stem)
        if pdpat.search(ttl) or f.parent==P('.'):
            s=text(description(t))
            n=len(re.findall(r'critical diameter|critical casting|critical rod|maximum diameter|临界直径|臨界直径|最大直径|临界尺寸',s,re.I))
            records.append([f.stem,ttl,n,f.as_posix()])
        for k,v in refs(t):
            if pdpat.search(v):
                if not re.search('glass|amorph|alloy|non-crystal|非晶|合金|金属ガラス|金属玻璃',v,re.I):continue
                if re.search(r'thin.film|adhesive|wire|insulating|membrane|particle|powder|resin|electrode|solder|coating|catalyst|paste',v,re.I):continue
                net[k]=(v,f.stem)
    table('patent_local.csv','id title diameter_terms path',records)
    new=[[k,*v] for k,v in sorted(net.items()) if k not in seen]
    table('patent_links.csv','id title from',new)
    print(len(seen),'prior/current patent html,',len(records),'local candidates,',len(new),'new links')
if __name__=='__main__':run()
