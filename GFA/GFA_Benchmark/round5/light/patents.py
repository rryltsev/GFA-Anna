"""Index published patents via local HTML. Screening only. Confirm results against primary figures."""
from html import unescape
import json,re
from pathlib import Path as P
from collections import Counter,defaultdict
def patents_at(base):
 return sorted(f for f in P(base).glob("*.html") if re.fullmatch(r"[A-Z]{2,3}\d+[A-Z]\d?",f.stem))
allpat=patents_at('.')
oldpat=patents_at('../../round4/light')
seen={p.stem for p in oldpat+allpat}
blocked=set(json.loads(P('blocked.json').read_text(encoding='utf-8-sig')))
def norm(s):return re.sub(r'\s+',' ',unescape(re.sub(r'<[^>]+>','',s))).strip()
def linked(f):
 s=P(f).read_text(encoding='utf8')
 for t in re.findall(r'<tr\b[^>]*>(.*?)</tr>',s,re.S):
  pn=re.findall(r'itemprop="publicationNumber">([^<]*)<',t)
  ttl=re.findall(r'<td itemprop="title">(.*?)</td>',t,re.S)
  if not pn or not ttl:continue
  yield (pn[0],norm(ttl[-1]))
def network(includeold=False):
 cand={}
 for f in allpat+(oldpat if includeold else []):
  for pn,ttl in linked(f):
   if pn in seen:continue
   if not re.search(r'amorphous|glass|non-crystal|noncrystal|non.crystalline|bulk alloy|glassy',ttl,re.I):continue
   if re.search(r'thin film|ribbons|powder|wire|coating|cement|polymer|tape|spray|sheet|semiconductor|spontaneous',ttl,re.I):continue
   cand[pn]=ttl
 return cand
def body(p):
 s=P(p).read_text(encoding='utf8')
 start=s.rfind('<section itemprop="description"')
 end=s.rfind('<section itemprop="claims"')
 if end<start:end=-1
 return s[start:end] if start>0 else s
def formulae(t):
 t=norm(t)
 ff=[re.sub(r'\s+','',f) for f in re.findall(r'(?<![a-z])(?:[A-Z][a-z]?\s*\d+(?:\.\d+)?\s*){3,7}',t)]
 groups=defaultdict(set)
 for f in ff:
  parsed=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
  if len(parsed)!=3 or abs(sum(float(v) for _,v in parsed)-100)>0.15:continue
  chem='-'.join(sorted(k for k,v in parsed))
  groups[chem].add(f)
 return groups
def report(name):
 t=body(name+'.html')
 atoms=formulae(t)
 explicit={k:len(v) for k,v in atoms.items() if k not in blocked}
 no={k:len(v) for k,v in atoms.items() if k in blocked}
 d=len(re.findall(r'critical (?:casting |glass |rod |sample |bar )?(?:thickness|diameter|size)|临界直径|临界尺寸|最大直径|largest diameter|maximum diameter',norm(t),re.I))
 return dict(name=name,explicit=explicit,excluded=no,d=d,size=len(t),tables=len(re.findall(r'<table\b',t)),title=norm(re.search(r'<title>(.*?)</title>',P(name+'.html').read_text(encoding='utf8'),re.S)[1]).split(' - ')[1][:120] if ' - ' in norm(re.search(r'<title>(.*?)</title>',P(name+'.html').read_text(encoding='utf8'),re.S)[1]) else '')
def ranking(ids,details=False):
 for i in ids.split():
  if not P(i+'.html').is_file():continue
  r=report(i)
  if details or r['explicit'] or r['d'] and r['tables']:print(i,r['title'][:42],r['d'],r['tables'],r['explicit'],r['excluded'] if details else '')
if __name__=='__main__':
 checks=[]
 for file in allpat:
  try:checks.append(report(file.stem))
  except Exception as e: print(file.stem,e)
 P('patent_checks.json').write_text(json.dumps(checks,indent=2,ensure_ascii=False),encoding='utf8')
 P('links.json').write_text(json.dumps(network(True),indent=2,ensure_ascii=False),encoding='utf8')
