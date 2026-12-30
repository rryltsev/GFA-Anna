"""W11 local probe. Fractional concentrations, uncommon layouts and minimal counts in tables."""
from pathlib import Path as P
import os,hashlib,csv,json,re,html
from collections import Counter
root=P(__file__).resolve().parent
os.chdir(root)
base=root.parents[2]
def rows(f,sep=','):
 with P(f).open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp,delimiter=sep))
def write(name,header,data):
 with open(name,'w',encoding='utf-8-sig',newline='')as fp:
  w=csv.writer(fp);w.writerow(header.split(','));w.writerows(data)
def obj(name):return json.loads(P(name).read_bytes())
old={r['pub']:r['family'] for r in rows('../../w08/cross/aliases.csv')}
masked=set((base/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
def strip(s):return ' '.join(html.unescape(re.sub('<[^>]*>','',s)).replace('\u2009',' ').split())
def all_patents():
 src=obj('../../w08/cross/baseline.json')
 for one in rows('../../w04/pt/pages.csv'):src.setdefault(one['path'],one['sha256'])
 for f in sorted(P().glob('dm_*.html')):src[str(f.relative_to('.'))]=hashlib.sha256(f.read_bytes()).hexdigest()
 for p,digest in sorted(src.items()):
  name=P(p).stem.replace('dm_','')
  z=P(p) if p.startswith('dm_') else base/p
  b=z.read_bytes()
  assert hashlib.sha256(b).hexdigest()==digest
  t=b.decode('utf8','replace')
  title=re.search('<title>(.*?)</title>',t,re.S)
  if not title:continue
  title=strip(title[1])[:122]
  t=t.partition('<section itemprop="description"')[2].partition('<section itemprop="claims"')[0]
  yield p,name,old.get(name,''),title,t
num=r'(?:\d+(?:\.\d+)?|\.\d+)'
def decode(cell):
 cell=cell.replace('−','-')
 cell=re.sub(r'(?<=\d),\s*(?=\d)','.',cell)
 found=re.findall(r'([A-Z][a-z]?)\s*('+num+r')',cell)
 if len(set(e for e,v in found))!=len(found):return []
 return [(e,float(v))for e,v in found if float(v)>0]
def probe():
 out=[];minimum=[];headers=[];accepted=[]
 for path,name,fam,title,t in all_patents():
  tr=re.findall(r'<tr\b[^>]*>(.*?)</tr>',t,re.S)
  ct=Counter();nt=0;ttl=''
  for i,raw in enumerate(tr,1):
   cells=[strip(x)for x in re.findall(r'<t[dh]\b[^>]*>(.*?)</t[dh]>',raw,re.S)]
   if not cells:continue
   line=' | '.join(cells)
   if re.match(r'(?i)Table\s+\d+',line):ttl=line[:24]
   if re.search(r'(?:glass|thickn|rod|diamet|mm\b|dmax|dcr|quench)',line,re.I) and len(cells)>1 and len(line)<240:headers.append([path,name,fam,i,ttl,line])
   for cell in cells:
    v=decode(cell)
    if len(v)<2:continue
    total=sum(val for e,val in v)
    if abs(total-1)<.0005:units='per1'
    elif abs(total-100)<.10:units='per100'
    else:continue
    ct[len(v)]+=1
    if len(v)!=3:continue
    nt+=1
    key='-'.join(sorted(e for e,z in v))
    form=''.join(e+('%g'%(val*(100 if units=='per1' else 1))) for e,val in v)
    out.append([path,name,fam,i,ttl,units,key,form,int(key in masked),line[:270]])
  dtext=strip(t)
  count=len(re.findall(r'(?i)critical (?:rod |casting |casting rod |sample |glass )?(?:thickness|diameter|size)|临界直径|临界尺寸|最大直径|largest diameter|maximum diameter',dtext))
  minimum.append([path,name,fam,len(tr),count,nt,min(ct.keys() or ['']),dict(ct),title])
 write('fraction_scan.csv','path,pub,family,row,table,scale,system,formula,mask762,text',out)
 write('minima.csv','path,pub,family,rows,markers,ternary,minimum,counts,title',minimum)
 write('headers.csv','path,pub,family,row,table,header',headers)
 if __name__=='__main__':print(len(minimum),len(out),len(headers),Counter((r[2],r[6])for r in out if r[5]=='per1'))
if __name__=='__main__':probe()
