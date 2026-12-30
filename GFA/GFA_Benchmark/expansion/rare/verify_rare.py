"""Reconcile local records to source cells and experimental protocol descriptions. No model scoring."""
from pathlib import Path
import csv, hashlib, json, re, sys, collections
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'local_lib'))
import pymupdf as fitz
def read(name):return list(csv.DictReader((D/(name+'.tsv')).open(encoding='utf-8-sig'),delimiter='\t'))
rows=read('all_mg')
srcs={Path(r['path']).name:r for s in (D/'download.jsonl').read_text(encoding='utf8').splitlines() if (r:=json.loads(s))['status']=='ok'}
up=json.loads((D/'uporov_source.json').read_text(encoding='utf8'))
srcs[Path(up['path']).name]=dict(**up,url='https://doi.org/10.1016/j.ssc.2023.115158',date='')
descs={
rows[0]['file']:('10.1038/s41598-017-03643-7','4-8,10,11','pp 3-7 F1-5 T1-4 + Methods p9','CC BY 4.0'),
'MgCuYb.pdf':('10.1016/j.actamat.2017.02.013','2,3,5,6','pp 189-190 192-193 Sec 3 T1-3','all rights reserved / local analysis only'),
'-JMR-S0884291415003192a.pdf':('10.1557/jmr.2015.319','4','Table I','local analysis only'),
'CN102534434A.pdf':('CN102534434A','5-7,11,12','0032-0041 T1 + F6 F7','patent publication'),
'14694acf-bf62-4879-8471-a3fbc045c7d8.pdf':('10.1016/j.mtla.2019.100419','2,6','experimental + T2','local analysis only'),
Path(up['path']).name:('10.1016/j.ssc.2023.115158','3,4','T1 + F2','local analysis only')}
for pii,doi,N in [('S0966979512003688','10.1016/j.intermet.2012.09.015',3),('S0966979509001307','10.1016/j.intermet.2009.04.012',4),('S0925838811020664','10.1016/j.jallcom.2011.10.097',2)]:
 for i in range(1,N+1):descs[pii+'-gr'+str(i)+'.jpg']=(doi,'','Fig. '+str(i),'publisher figure / local analysis only')
with (D/'sources.csv').open('w',encoding='utf-8-sig',newline='') as out:
 w=csv.writer(out);w.writerow('source_file doi pdf_pages pages_read_visual locator license extractor sha256 url retrieved_utc'.split())
 for file,(doi,pages,loc,lic) in descs.items():
  f=D/file;s=srcs[file]
  assert hashlib.sha256(f.read_bytes()).hexdigest()==s['sha256']
  w.writerow([file,doi,len(fitz.open(f)) if f.suffix=='.pdf' else '',pages,loc,lic,'builtin_vlm',s['sha256'],s['url'],s['date']])
audit=[]
for r in rows:
 page=int(r['page'])+(0 if r['source']=='Laws17' else -188)
 with fitz.open(D/r['file']) as pdf:
  txt=' '.join(pdf[page].get_text().split())
 assert r['formula'] in txt,r
 part=txt.split(r['formula'])[-1].split()
 if part[0]=='[13]':part.pop(0)
 if not r['location'].startswith('T4.'):
  z=part.pop(0)
  assert z==r['Zc_published'] or float(z)==float(r['Zc_published']),(z,r)
 for n,i in zip(['Dc_published','Tg','Tx','Tl'],[0,1,2,5]):
  x=part[i]
  assert (r[n] in ('','-') and x in ('—','e')) or x==r[n] or float(x)==float(r[n]),(n,x,r)
 audit.append({'file':r['file'],'page':page+1,'location':r['location'],'status':'checked_visual_and_text','formula':r['formula']})
with (D/'check.jsonl').open('w',encoding='utf8') as out:
 for a in audit:out.write(json.dumps(a)+'\n')
mask=set(json.loads((D.parent/'design.json').read_text(encoding='utf-8-sig'))['mask'])
groups=collections.defaultdict(list)
for r in read('primary'):
 sy='-'.join(sorted(re.findall('[A-Z][a-z]*',r['formula'])))
 assert sy not in mask
 groups[sy].append(r)
for sy,g in groups.items():
 assert len(set(r['formula'] for r in g))>=5
 print(sy,len(g))

