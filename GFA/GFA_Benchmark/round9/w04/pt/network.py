"""Read pre-w04 patent pages, select related families and screen public documents locally."""
from pathlib import Path
import csv,hashlib,html,re,json,sys
from collections import defaultdict,Counter
D=Path('round9/w04/pt')
def clean(s):return ' '.join(html.unescape(re.sub(r'<[^>]*>','',s)).split())
def load(p):return p.read_text(encoding='utf8',errors='replace')
def prop(t,key):
 m=re.search(r'itemprop="(?:'+key+r')">(.*?)</',t,re.S)
 return clean(m[1]) if m else ''
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,fields,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f);w.writerow(fields.split());w.writerows(rows)
def old():
 paths={}
 for p in sorted(Path().glob('round[4-9]/**/*.html')):
  if not re.fullmatch(r"[A-Z]{2,3}\d+[A-Z]\d?",p.stem):continue
  if p.parts[0]=='round9' and p.parts[1] not in ('light','transition','w02','w03'):continue
  if p.stem not in paths or p.stat().st_size>=paths[p.stem].stat().st_size:paths[p.stem]=p
 return paths
def title(t):
 a=re.search(r'<title>(.*?)</title>',t,re.S)
 return clean(a[1]).split(' - ',1)[-1].rsplit(' - Google',1)[0] if a else ''
def linked(t):
 for k,tr in re.findall('<tr itemprop="(.*?)"[^>]*>(.*?)</tr>',t,re.S):
  if k=='legalEvents':continue
  yield [k,prop(tr,'publicationNumber|representativePublication'),prop(tr,'applicationNumber'),prop(tr,'priorityDate'),prop(tr,'assigneeOriginal'),prop(tr,'title')]
def index():
 pts=old();pages=list(pts.items())
 pages+=sorted((p.stem,p)for p in D.glob('*.html') if p.stem not in pts and re.fullmatch(r"[A-Z]{2,3}\d+[A-Z]\d?",p.stem))
 ids={x for x,p in pages}; matches=defaultdict(list);rows=[];details=[]
 extra={};provs=Counter()
 for x,p in pages:
  h=load(p);t=title(h)
  family=re.findall(r'<h2>ID=(\d+)</h2>',h)
  f=family[0] if family else ''
  seq=set()
  for k,i,a,w,o,u in linked(h):
   if x in ('US10161018B2','US20160340758A1'):
    if k in ('appsClaimingPriority','pubs','docdbFamily','countryStatus')or k.startswith('forward'):details.append([x,k,i,a,w,o,u])
   if not i or not u:continue
   if k.startswith('forward')or k.startswith('backward')or k=='similarDocuments':
    seq.add(i)
    if re.search(r'platinum|\bpt\b|铂|白金|Platin|プラチナ|noble metal|precious metal',u,re.I) or re.search('Glassimetal',o,re.I) or re.search(r'critical (?:rod )?diameter|glasses bearing|metallic glass.forming alloy|bulk glass.forming',u,re.I):
     matches[i].append((x,k,w,o,u))
  rows.append([x,p.as_posix(),sha(p),f,len(seq),t])
 write('pages.csv','patent path sha256 family linked title',rows)
 write('agppt.csv','source relation patent application priority assignee title',details)
 sel=[]
 for i,q in sorted(matches.items()):
  x,k,w,o,u=max(q,key=lambda l:len(l[3]))
  sel.append([i,int(i in ids),w,len(set(r[0]for r in q)),o,u,' '.join(sorted(set(a[0]for a in q)))])
 write('relevant.csv','publication saved priority links assignee title linked_by',sel)
 print(len(pts),'old',len(pages),'pages',len(sel),'related')
 for i,b,w,n,o,u,_ in sel:
  if not b and '--list' in sys.argv:print(i,w,n,u[:68])
def get(nums):
 from round9.catalog import fetch as net
 net.folder=D
 assert all(re.fullmatch(r"[A-Z]{2,3}\d+[A-Z]\d?",i) for i in nums)
 net.parallel([(x+'.html','https://patents.google.com/patent/'+x+'/en')for x in nums if x not in old()])
if __name__=='__main__':
 if '--fetch' in sys.argv:get(sys.argv[2:])
 else:index()
