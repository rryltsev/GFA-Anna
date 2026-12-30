"""Local title screening. No materials data or predictions are prerequisites."""
import re, json, html, csv
from pathlib import Path as P
def read(f):
 return P(f).read_text(encoding='utf-8-sig',errors='ignore')
def j(f):
 return json.loads(read(f))
def write(f,o):
 P(f).write_text(json.dumps(o,ensure_ascii=False,indent=1),encoding='utf8')
def table(f,o):
 with open(f,'w',encoding='utf-8-sig',newline='') as g:
  w=csv.DictWriter(g,fieldnames=list(o[0]));w.writeheader();w.writerows(o)
def norm(t):
 return html.unescape(re.sub(r'\s+',' ',re.sub(r'<[^>]+>','',t or ''))).strip()
mmp={}
for f in sorted(P('.').glob('mmp????_*.htm')):
 t=read(f)
 for x in re.findall(r'<li[^>]*>(.*?)</li>',t,re.S):
  title=re.findall(r'href="(?:cn_)?down_detail.php\?id=\d+"[^>]*>(.*?)</a>',x,re.S)
  if not title:continue
  title=norm(title[0]);pdf=re.findall(r'href="([^"]+?\.pdf)"',x,re.I)
  url='https://mmp.iphy.ac.cn/'+pdf[0].lstrip('/') if pdf else ''
  mmp[title]={'title':title,'file':f.name,'pdf':url}
oa={}
for f in sorted(P('.').glob('OA_*.json')):
 if f.name.endswith('meta.json'):continue
 z=j(f);rows=z['results']
 for r in rows:
  title=norm(r['title'])
  oa[r['id']]={'title':title,'file':f.name,'doi':r.get('doi') or '', 'year':r['publication_year'],'link':(r.get('open_access') or {}).get('oa_url') or ''}
A=list(oa.values())
M=list(mmp.values())
def pick(s,pat,neg='(?!)',a=0,n=120,truncate=135):
 out=[(i,x['title']) for i,x in enumerate(s) if re.search(pat,x['title'],re.I) and not re.search(neg,x['title'],re.I)]
 print(len(out));print('\n'.join(str(i)+' '+t[:truncate] for i,t in out[a:a+n]))
if __name__=='__main__':
 print(len(A),len(M))
 if A:table('openalex.csv',A)
 if M:table('mmp.csv',M)
