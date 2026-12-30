"""Deterministic offline audit from the local evidence."""
from pathlib import Path
import runpy
D=Path(__file__).resolve().parent
globals().update({k:v for k,v in runpy.run_path(str(D/'reserve.py')).items()if not k.startswith('__')})
runpy.run_path(str(D/'trace_check.py'))
reference_urls=url
from urllib.parse import urljoin
import html,collections
HOST='https://smse.seu.edu.cn'
def clean(x):
 return re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>','',x)).replace('\u200b','')).strip()
def links(x):
 for tag,text in re.findall('<a\\b([^>]*)>(.*?)</a>',x,flags=re.S|re.I):
  url=re.search(r'''href\s*=\s*["'](.*?)['"]''',tag,flags=re.S|re.I)
  if url and url[1]:
   yield clean(text),urljoin(HOST,html.unescape(url[1]))
archives={}
for p in sorted(D.glob('lab*.html')):
 t=p.read_text('utf8',errors='ignore');archives[p.name]=list(links(t))

def canon(t):return re.sub(r'[\W_]+','',t.lower()).replace('authorlinksopenoverlaypanel','')
def ispg(u):return re.search('/mmlab/[0-9]{4}/[0-9]{4}/c[0-9]+a[0-9]+/page.htm',u)
tid={};arts=[]
for k in ('lab24718.html','lab24708.html','lab27576.html'):
 for title,url in archives[k]:
  if not ispg(url):continue
  key=canon(title)
  if key not in tid:tid[key]=len(tid)
  arts.append(dict(id=f'L{tid[key]:03}',archive=k,title=title.replace('\xad',''),url=url.replace('http:','https:',1)))
uniq={}
for r in arts:
 if r['id'] not in uniq:uniq[r['id']]=r

def savejob(f,rows): (D/(f+'.json')).write_text(json.dumps(rows,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def job(n,u,ref=None): return dict(name=n,url=u,ref=ref or '')
noname=sorted({r['url'] for r in arts if not r['title']}-{r['url']for r in arts if r['title']})
for i,u in enumerate(noname):uniq[f'X{i:02}']=dict(id=f'X{i:02}',archive=next(v['archive'] for v in arts if v['url']==u),title='',url=u)
def articles(ids):
 res=[]
 for i in ids:
  k=f'L{i:03}'if isinstance(i,int) else i;r=uniq[k]
  ref=HOST+'/mmlab/'+r['archive'][3:-5]+'/list.htm'
  res.append(job(k+'.html',r['url'],ref))
 return res

def tag(text,pattern):return m[1]if (m:=re.search(pattern,text,re.S|re.I))else ''
def page(p):
 t=p.read_text('utf8',errors='ignore')
 title=clean(tag(t,'<title>(.*?)</title>'))
 src=tag(t,r'''pdfsrc="([^"]+)"''')or tag(t,r'''href="([^"]+\.pdf)"''')
 u=urljoin(HOST,src).replace('http:','https:')if src else ''
 off=[url for k,url in links(t)if not re.search(r'(smse|www)\.seu\.edu\.cn',url)and url.startswith('http')]
 content=clean(tag(t,"wp_articlecontent'>(.*?)(?:<div|</div)"))
 return title,u,off,content
pages={}
for k,r in uniq.items():
 p=D/(k+'.html')
 if p.exists():pages[k]=page(p)

cn='https://non-crystal.nimte.ac.cn';en='https://non-crystalline.nimte.ac.cn'
nimarch={}
for lang,base in [('zh',cn),('en',en)]:
 t=(D/f'nimte_{lang}.html').read_text('utf8',errors='ignore')
 for title,url in links(t):
  if re.match('^20[12][0-9]',title) and 'view-'in url:
   year=title[:4];nimarch[lang+year]=url.replace(HOST,base)

nimlist=[]
for k,u in sorted(nimarch.items()):
 p=D/('nim'+k+'.html')
 if not p.exists():continue
 t=p.read_text('utf8',errors='ignore')
 for part in re.findall(r'<(?:li|p)\b[^>]*>(.*?)</(?:li|p)>',t,flags=re.S|re.I):
  for title,url in links(part):
   if url.endswith('.pdf'):
    base=en if k.startswith('en')else cn
    nimlist.append(dict(id=f'N{len(nimlist):03}',year_code=k,paper=clean(part),page=u,url=url.replace(HOST,base)))

def load(n):return json.loads((D/(n+'.json')).read_text('utf8'))
merged={};parents={}
def insert(p,r):
 if r and r.get('paperId'):
  key=((r.get('externalIds')or{}).get('DOI')or('s2:'+r['paperId'])).lower().strip()
  if key not in merged:merged[key]=dict(key=key,title=r.get('title',''),year=r.get('year'),open_url=(r.get('openAccessPdf')or{}).get('url',''))
  parents.setdefault(key,set()).add(p)
for fp in sorted(D.glob('cx_*.json')):
 for e in load(fp.stem)['data']:insert(fp.stem,e['citingPaper'])
for fp in sorted(D.glob('ax_*.json')):
 for e in load(fp.stem)['data']:insert(fp.stem,e)
seed=load('seed')
init=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
records=read('round9/w06/minor/index.csv')
seen={}
for f in ['round9/w06/minor/index.csv','round9/w08/ni/graph.csv','round9/w06/ni/forward.csv','round9/w06/ni/exforward.csv','round9/w03/transition/citing.csv']:
 for r in read(f):
  key=(r.get('doi')or r.get('key')or r.get('citing_doi')or '').lower()
  if key in merged:seen.setdefault(key,[]).append(f)
idx=list(sorted(merged));pos={k:i for i,k in enumerate(idx)}
def shortlist(i,limit=102):
 key=idx[i];r=merged[key]
 print(i,'*'if key in seen else '-',r['year'],r['title'][:limit])

# `TmR` represents citations of the Huo 2012 paper already held locally.
for v in load('TmR')['data']:insert('TmR',v['citingPaper'])
for k in list(merged):
 merged[k]['title']=clean(merged[k]['title'])
 merged[k]['parents']='|'.join(sorted(parents[k]))
 merged[k]['earlier_index']='|'.join(sorted(set(seen.get(k,()))))
write('network.csv',[merged[k]for k in sorted(merged)])
write('NIMTE.csv',nimlist)
AUTHORS={}
for p in D.glob('sx_*.json'):
 for a in load(p.stem).get('authors',[]):
  AUTHORS.setdefault(a['authorId'],set()).add(a['name'])
kinds=[]
for p in sorted(D.glob('ax_*.json')):
 aid=p.stem[3:]
 kinds.append(dict(group='author',key=aid,label=' | '.join(sorted(AUTHORS.get(aid,{'Huo J.T.'}))),file=p.name,hits=len(load(p.stem)['data'])))
seed.update(Jin24='10.1016/j.jmrt.2024.09.026',Huo17='10.7498/aps.66.176409',M204='10.1016/j.jnoncrysol.2012.05.008')
for k,d in seed.items():
 p='cx_'+k if k!='M204' else 'TmR'
 kinds.append(dict(group='citations',key=k,label=d,file=p+'.json',hits=len(load(p)['data'])))
write('probes.csv',kinds)
for r in log:
 if r['status']=='ok':assert r['sha256']==sha(D/r['name'])
write('sources.csv',[{k:r.get(k,'')for k in ('name','url','ref','date','final_url','size','sha256','status')}for r in log])
qs=[]
for p in sorted(D.glob('*.jsonl')):
 if p.stem in ('blocks','download'):continue
 for i,l in enumerate(p.read_text('utf8').splitlines()):
  r=json.loads(l);qs.append(dict(topic=p.stem,number=i,query=r['q'],results=json.dumps(r['results'],ensure_ascii=False)))
write('queries.csv',qs)
paper_disposition={
3:'Gd-Co-Al, hydrogenated powders. Mask 762.',
12:'High-entropy hydride powders. Multiple RE.',
25:'Fe-Co-B-Si-C-P ribbon.',
27:'High entropy alloys and polymers, page metadata only.',
30:'Tb55Co20Al24Si1, gas atomized powder.',
40:'Gd55Co17.5Al27.5, powder. 7 mm points back to ref. 28. Mask 762.',
43:'Dy55Co20Al25. Fig. 1b control repeats earlier composition and dc. See conflicts.csv and trace_check.csv.',
51:'Orthopaedic alloy, page metadata only.',
55:'Cu46Zr42Al7Y5, four components.',
60:'Tb54Ni20Al26 tested as a 2 x 4 mm compression cylinder. Dy55Co20Al25 and Si variants previously observed. See reserve.csv.',
71:'Deposited glass. No new RE cast series.',
76:'Gd-Tb-Dy-Co-Al, five elements.',
82:'Gd20Tm20Er20Co20Al20 melt spun.',
83:'Gd-Dy-Er-Co-Al family with Si, five or six elements.',
85:'Gd55Co20Al25 dc=2 mm and Gd55Co20Al24.5Si0.5 dc=7 mm, cf CN112342475A. Gd ternary excluded.',
93:'Gd-Co-Al-Ho-Y, five elements.',
98:'Gd83Cu9Al8 ribbon, mask 762.',
100:'Gd-Co-Al-Y with RE substitution, four or five elements.',
105:'Gd55Co19Al24Si1Fe1 and Gd20Dy20Er20Co20Al20 casts, five elements.',
107:'Al-Co-Zr excluded by 762. Fig. 1 uses literature for x=14,16 and own measurements elsewhere.',
110:'DOI already handled w07/rare A8905, RE additions are fourth element. Exclude duplicate.',
111:'Fe71-xHoxNb6B23. Fe-B-Nb base only at x=0, other alloys four elements.',
117:'Gd25RE25Co25Al25, RE=Tb,Dy,Ho. Four components.',
119:'Fe71-xErxNb6B23. Fe-B-Nb at x=0 only.',
120:'Gd65Co15Al10Zr10, four elements and ribbons.',
131:'Er-Dy-Co-Al-RE, five elements.',
135:'Gd55Co20-xAl24Si1Fex, four or five elements.',
149:'Series based on Fe-Cu-B-Si-Nb, not a ternary RE casting study.',
151:'Cu-Ti-Zr, Al-Cu-Hf and Al-Cu-Zr excluded. Mechanical test rods.',
152:'Fe-Dy-B-Nb, rods for mechanical tests.',
158:'Gd55Co17.5Al24.5M3 rods. Four elements.'}
rows=[]
for k,r in uniq.items():
 if k=='L109':continue
 t,u,o,c=pages.get(k,('','',[],''))
 pdf=D/(k+'.pdf')
 status=paper_disposition.get(int(k[1:]),'No unambiguous anchor title. Page unavailable.'if k.startswith('X')else 'Title screen only, no clear candidate.')
 if k=='L081':status='Shao 2021 reviewed w08. Reused for trace comparison only.'
 if k=='L112':status='Gd-Co-Al excluded by 762.'
 key=getdoi(pagesof(pdf)[0])if pdf.exists()else''
 if k=='L055':key='10.1088/2752-5724/acbdb4'
 rows.append(dict(**r,landing_title=t,link=u,doi=key,pdf=pdf.name if pdf.exists()else'',status=status))
write('SEU.csv',rows)
cp=pagesof(D/'CN112342475A.pdf')
url=reference_urls
assert '临界直径(D)'in cp[11] and all('制备过程参照实施例'+str(n)in cp[p-1]for n,p in [(1,7),(3,7),(4,8),(5,9)])
assert all('临界直径由'+str(d)+'mm'in cp[p-1] for d,p in [(2,7),(4,7),(4,8),(4,9)])
assert '2mm Ho55Co20Al24Si1'in cp[8]and 'Dy55Co20Al24Si1'in cp[7]
lit=pagesof(loc['Li08'])[2]
comp=[]
def compare(f,n,key,part,method,xrd,why):
 assert total(f)==100 and len(chem(f))==3
 comp.append(dict(system=system(f),formula=f,critical_mm=n,source=key,url=url[key],location=part,protocol=method,XRD=xrd,relation=why,mask762=int(system(f)in ini),older_collection=int(system(f)in mask),new_reserve=0))
for i,(R,d0,d,tg,tx)in enumerate([('Gd',2,2,601,670),('Tb',3,4,613,686),('Ho',3,4,658,730),('Dy',3,4,632,705)],1):
 f=R+'55Co20Al25'
 assert R+'55Al25Co20 '+str(d0)+' 'in lit
 compare(f,d0,'Li08','1081, Table 2','suction into copper mold','text, Fig. 1','Li 2008, 10.1016/j.jnoncrysol.2007.08.022')
 compare(f,d,'CN112342475A',f'PDF 12–13 Table 1, control {i}, Tg/Tx {tg}/{tx} K','suction into water-cooled Cu mold, matched example','not shown for these controls','new source for known compositions. Do not pool with other protocols.')
compare('Ho55Al25Co20',5,'Z12','4065, Fig. 1; round3/light/primary.tsv Fig1.12','Cu injection','reported in round3','existing Ho series; control in CN112342475A 4 mm')
compare('Dy55Co20Al25',4,'S21','p. 2 Fig. 1a, p. 3 §§2,3.1','Cu mold','Fig. 1a','same point as w08')
compare('Dy55Co20Al25',4,'L043','984–985, Fig. 1b','Cu mold, cylinders mentioned in DMA paragraph','Fig. 1b','high trace similarity to S21')
compare('Gd55Co20Al25',2,'L085','30 Fig. 1a, abstract','Cu mold, rods','Fig. 1a','as in patent. Mask 762.')
write('conflicts.csv',comp)
assert set(v['kind']for v in res)=={'sample'} and len(res)==len(set(chem(v['formula'])for v in res))==3
audit=dict(mask762=len(ini),prior_plus_mask=len(mask),prior_round8_rows=len(read('round8/Резерв.csv',';')),prior_round9_rows=len(night),archive_named=sum(bool(x['title']) for x in rows),untitled_urls=len(noname),SEU_landing_pages=len(pages),archive_PDFs=sum(bool(x['pdf'])for x in rows),NIMTE_pdf_links=len(nimlist),queries=len(qs),DOI_probes=len(seed),author_probes=len(kinds)-len(seed),network_keys=len(merged),network_doi=sum(not k.startswith('s2:')for k in merged),earlier_index=len(seen),new_samples=len(res),uncertain_in_reserve=0,unresolved_samples=1,eligible=0)
js('audit.json',audit)
print(audit)
blocks=[];docs=[]
def add(key,entries):
 f=Path(loc.get(key,D/(key+'.pdf')))
 with pm.open(f) as doc:
  for page,asset,txt in entries:
   a=f'{key}_{page}{asset}.jpg'
   assert (D/a).is_file() and 1<=page<=len(doc)
   blocks.append(dict(id=f'{key}-{page}',document=f.name,page=page,order=1,type='mixed',content=txt,asset=a))
  seq=[v[0] for v in entries]
  docs.append(dict(name=f.name,url=url[key],sha256=sha(f),pages=len(doc),requested=seq,reviewed=seq,gaps=[],method='builtin_vlm',reason='local processing only',scope='Targeted visual evidence with text anchors. One summary block per selected page or crop.'))
add('M204',[(3,'','Первая тройка Tm60Al20Co20, стержень Ø3 мм. ДСК 653/681 К. Во второй строке Al и Co переставлены относительно текста, см. uncertain.csv. Третий сплав с Y четверной.')])
add('M215',[(1,'','У Er60Ni20Al20−xGdx, x=0,1,2,3, диаметр стержня 1 мм. Плавка в аргоне, всасывание в медную форму.'),(2,'','Рис. 1 относится к x=3. Приведённая здесь аморфная доля не применима к x=0.'),(3,'','У x=0 есть индивидуальные экспериментальные кривые на рис. 3, 5.')])
add('Huo17',[(12,'','У Tm56 перепутаны 20 и 24 ат.% Al и Co между подписями и графиком. Сопоставление рис. 21 с §3.2.1.'),(14,'','§3.2.2.3 и рис. 25, 26 повторяют несовпадение.')])
add('L043',[(2,'','Плавка в Ar с титановым геттером, пять переплавов и литьё в медную форму. В описании измерений указаны цилиндры.'),(3,'xrd','Рис. 1b. Dy55Co20Al25 4 мм. Условные обозначения B0,5 и Si0,5 отвечают 5 и 10 мм. Si0,5 противоречит другим обозначениям.')])
add('LuoSI',[(2,'','Для DyCoAl и DySi1 указаны 627/690 и 631/705 К, дополнительная таблица S1.')])
add('L060',[(2,'method','При сжатии применяются цилиндры Ø2×4 мм. Медная форма указана в описании серии с Dy.'),(3,'','Рис. 2g–i. Tb54Ni20Al26 исследован при сжатии.'),(4,'','Рис. 3c. ПЭМ для Tb54Ni20Al26, иной эксперимент. Диаметр отливки здесь не уточнён.')])
add('L085',[(3,'','Рис. 1a. Сравниваются Gd55Co20Al25 и Gd55Co20Al24,5Si0,5. У тройки 2 мм, у четверки 7 мм.')])
add('CN112342475A',[(6,'','Титановый геттер и дуговая плавка в Ar. Медная водоохлаждаемая форма, всасывание.'),(7,'','Контроли Gd и Tb. Для них указана привязка к процессу примеров 1 и 3.'),(8,'','Контроль Ho, 4 мм. В примере 5 состав с Dy.'),(9,'','Контроль Dy, 4 мм. В §0097 название Ho вместо Dy для ДСК.'),(12,'','В разделе сравнения размеров и температур D прямо обозначен как критический диаметр.'),(13,'table','Таблица 1. Контроли Gd, Tb, Ho и Dy дают 2, 4, 4 и 4 мм соответственно для RE55Co20Al25.'),(14,'formula','У рентгенограмм на рис. 2 указаны добавки Si. Для контроля без Si индивидуальные рентгенограммы не приведены.')])
add('M2010',[(3,'','Серия содержит несколько редкоземельных металлов.'),(4,'','Критические диаметры исследованных многокомпонентных сплавов не относятся к исходным тройкам.')])
for n,t in [(1,'Дифрактограмма Tb54Ni20Al26 с широкими гало.'),(2,'Кривая ДСК для Tb54Ni20Al26. Подпись Dy55Co20Al25Si3 даёт сумму 103 ат.% вместо Al22 в табл. S1.')]:
 a=f'ShaoSI_F{n}.jpg'
 assert (D/a).is_file()
 blocks.append(dict(id=f'ShaoSI-F{n}',document='ShaoSI.docx',page=None,order=n,type='figure',content=t,asset=a))
docs.append(dict(name='ShaoSI.docx',url=urls['ShaoSI.docx'],sha256=sha(D/'ShaoSI.docx'),figures=['S1','S2'],table='S1',method='builtin_vlm_and_local_XML',gaps=[]))
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
(D/'document.md').write_text('# Выборочная сверка рисунков и таблиц\n\n'+'\n'.join(f"## {b['id']}\n\n[{b['document']}]({b['asset']})\n\n{b['content']}\n"for b in blocks),encoding='utf8')
js('extraction.json',dict(summary='Selected observations, not complete transcriptions. Figures checked visually from local images. No cloud OCR.',documents=docs,block_count=len(blocks)))

