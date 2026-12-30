"""Enumerate candidate compositions from table cells. All hits require primary review."""
from round9.w04.pt.network import *
from string import ascii_uppercase
rx=re.compile(r'(?<![A-Za-z])(?:[A-Z][a-z]?\d+(?:\.\d+)?){3,10}(?![a-zA-Z])')
def formulas(x):
 x=re.sub(r'(?<=\d),\s*(?=\d)','.',x)
 for m in rx.finditer(x):
  f=m[0];v=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
  vals={e:float(q)for e,q in v}
  if len(vals)!=3 or len(v)!=3 or abs(sum(vals.values())-100)>.051 or min(vals.values())<=0:continue
  yield '-'.join(sorted(vals)),f
def body(t):
 if '<section itemprop="description"' not in t:return ''
 return t.split('<section itemprop="description"')[-1].split('<section itemprop="claims"')[0].split('<section itemprop="family"')[0]
def scan():
 pages=list(csv.DictReader((D/'pages.csv').open(encoding='utf-8-sig')))
 blocked=set(Path('round8/mining/excluded.txt').read_text().splitlines())
 hits=[];overview=[];audit=[];pt=[];tb1=[]
 for info in pages:
  i=info['patent'];fam=info['family']
  p=Path(info['path']);assert sha(p)==info['sha256']
  t=body(load(p))
  contents=clean(t)
  nm=len(re.findall('critical (?:rod |casting |sample |glass )?(?:thickness|diameter|size)|临界直径|临界尺寸|最大直径|largest diameter|maximum diameter',contents,re.I))
  tr=re.findall(r'<tr\b[^>]*>(.*?)</tr>',t,re.S)
  track='';n=0;rows=defaultdict(set)
  for ix,u in enumerate(tr):
   line=clean(u)
   if re.match(r'TABLE\s+\d+',line.upper()):track=line.split()[1]
   cells=[clean(c)for c in re.findall(r'<t[dh]\b[^>]*>(.*?)</t[dh]>',u,re.S)]
   if i=='US11384417B2' and len(cells)==2 and cells[0].isdigit():
    z=re.sub(r'(?<=\d),\s*(?=\d)','.',cells[1])
    tb1.append([ix+1,cells[0],z,next(formulas(z),[''])[0]])
   for key,f in set(formulas(line)):
    hits.append([i,fam,ix+1,track,key,f,int(key in blocked),len(cells),line[:167]])
    rows[key].add(f);n+=1
  parsed=defaultdict(set)
  for key,f in formulas(contents):
   parsed[key].add(f)
   if key=='Ag-P-Pt':pt.append([i,fam,f])
  for key,fs in sorted(parsed.items()):overview.append([i,fam,key,int(key in blocked),len(fs),len(rows[key]),nm,' '.join(sorted(fs))])
  audit.append([i,fam,len(t),nm,len(tr),n,sum(map(len,parsed.values()))])
 write('tables.csv','publication family row table system formula blocked columns locator',sorted(hits))
 write('groups.csv','publication family system blocked distinct from_rows markers formulas',overview)
 write('screen.csv','publication family characters markers rows formula_rows distinct',audit)
 write('sulfur.csv','row number composition ternary',tb1)
 write('silver.csv','publication family formula occurrences',[[*k,v]for k,v in sorted(Counter(tuple(z)for z in pt).items())])
 print(len(pages),len(set(z['family']for z in pages if z['family'])),len([a for a in audit if a[2]>0]),sum(a[4] for a in audit),len(hits),len(overview),'page family valid row hit group')
 print('Sulfur',len(tb1),Counter(z[-1] for z in tb1),Counter(x[1]for x in tb1).most_common(3))
 print('Ag-P-Pt',Counter(x[0]for x in pt))
 for r in overview:
  if not r[3] and r[4]>=5:print(*r[:-1])
if __name__=='__main__':scan()
