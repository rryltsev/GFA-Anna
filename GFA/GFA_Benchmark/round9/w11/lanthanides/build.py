"""Offline verification for w11. All writes are in the directory of this file."""
from pathlib import Path
from decimal import Decimal
import os,sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import csv,re,json,collections,itertools,hashlib,math,pymupdf as pm
from pathlib import Path
def read(path,sep=','):
 with Path(path).open('r',encoding='utf-8-sig',newline='',errors='replace')as f:return list(csv.DictReader(f,delimiter=sep))
def load(p):return json.loads((D/p).read_text('utf8'))
def pg(n):
 with pm.open(D/(n+'.pdf'))as z:
  return [' '.join(p.get_text().split())for p in z]
def hit(n,s,maxn=5,left=40,right=40):
 for i,p in enumerate(pg(n)):
  m=re.search(s,p,re.I)
  if not m:continue
  print(i+1,p[max(0,m.start()-left):m.end()+right])
  maxn-=1
  if not maxn:break

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def csvout(file,rows):
 with (D/file).open('w',encoding='utf-8-sig',newline='')as out:
  w=csv.DictWriter(out,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def jsout(f,d):(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def chem(z):
 z=''.join(z.split())
 ls=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',z)
 if ''.join(k+n for k,n in ls)!=z:return ()
 return tuple(sorted((k,Decimal(n))for k,n in ls))
def system(z):return '-'.join(k for k,n in chem(z))
def total(z):return sum(n for k,n in chem(z))
downloads=[json.loads(s)for s in (D/'download.jsonl').read_text('utf8').splitlines()]
links={z['name']:z['url'] for z in downloads if z['status']=='ok'}
for z in downloads:
 if z['status']=='ok':assert sha(D/z['name'])==z['sha256'],z['name']
blocked=set(Path('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines())
strict=read('round8/observations.csv')
strict9=set(r['system'] for r in strict)
more=set(r['system'] for r in read('round8/light/excluded.csv'))
assert (len(blocked),len(strict),len(strict9))==(762,120,9)
assert more-blocked==strict9|{'Ag-P-Pt'}
day=read('round8/Резерв.csv',';')
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w{i:02}/Резерв_{i:02}.csv') for i in range(2,11)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,66),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))+sorted(Path('round9/w10').glob('*/reserve.csv'))
raw=[r for f in priorfiles for r in read(f)if r.get('formula')]
cohort=read('round9/catalog/leads.csv')
proxies=read('data/bulk.csv')
daykey={chem(v['Состав, ат.%'])for v in day}
nightkey={chem(v['Состав, ат.%'])for v in night}
rawkey={chem(v['formula'])for v in raw}
def overlap(f):
 k=chem(f);s=system(f)
 q1=[v['source']+' '+v['row']for v in cohort if v['system']==s and chem(v['formula'])==k]
 q2=[v['source']+' '+v['source_row']for v in proxies if v['system_bulk']==s and chem(v['formula'])==k]
 return dict(system=s,formula=f,masked762=int(s in blocked),strict9=int(s in strict9),old_ag_p_pt=int(s=='Ag-P-Pt'),n_day_system=sum(v['Система']==s for v in day),n_night_system=sum(v['Система']==s for v in night),old_day=int(k in daykey),old_night=int(k in nightkey),old_raw=int(k in rawkey),earlier_proxy='|'.join(q1+q2))
prioridx=['round6/light/openalex.csv','round8/light/index.csv','round8/mining/catalog.csv','round9/w06/minor/index.csv','round9/w08/union.csv','round9/w09/union.csv','round9/w09/rare/network.csv','round9/w10/supp/literature.csv','round9/w03/lit/citations.csv']
def norm(s):
 return re.sub('[^a-z0-9]','',s.lower()) if s else ''
old_doi=set();old_title=set()
for p in prioridx:
 for r in read(p):
  d=(r.get('doi')or r.get('key') or'').lower().replace('https://doi.org/','')
  if d:old_doi.add(d)
  t=norm(r.get('title',''))
  if t:old_title.add(t)
network={}
def nadd(rec,group):
 if not rec:return
 title=rec.get('title','')or''
 doi=((rec.get('externalIds')or{}).get('DOI')or'').lower()
 id=doi or rec.get('paperId')or norm(title)
 if not id:return
 url=(rec.get('openAccessPdf')or{}).get('url','')or''
 z=network.setdefault(id,dict(key=id,doi=doi,title=title,year='',oa='',prior_idx=int(doi in old_doi or norm(title) in old_title),groups=[]))
 if group not in z['groups']:z['groups'].append(group)
 if url:z['oa']=url
 if rec.get('year'):z['year']=rec['year']
for p in sorted(D.glob('s2_*.json')):
 r=load(p.name)
 nadd(r,p.stem)
 for typ in ['citations','references']:
  for a in (r.get(typ)or[]):nadd(a,p.stem+':'+typ)
for p in sorted(D.glob('au_*.json'))+sorted(D.glob('bulk_*.json')):
 for a in load(p.name)['data']:nadd(a,p.stem)
for k in ['chGd','chSm']:
 for v in load(k+'.json')['message']['items']:
  nadd({'title':v.get('title',[''])[0],'externalIds':{'DOI':v.get('DOI','')},'year':v.get('published',{}).get('date-parts',[['']])[0][0]},k)
g=load('gdFe09.json')
nadd({'title':g['title'],'paperId':g['id'],'year':g['publication_year']},'gdFe09')
def eligible(title):
 if not re.search(r'amorph|glass|metallic|thermoplast|非晶|玻璃',title,re.I):return False
 if not re.search(r'\b(?:Sm|Gd|Pr|Tb|Dy|Ho|Tm|Lu|Er|Yb|Ce|La|Nd|RE|Y|Sc)(?![a-z])|lanthanide|rare.earth|钆|稀土|钐',title):return False
 return True
for i,(k,r) in enumerate(network.items()):
 r['groups']='|'.join(r['groups'])
 r['re_key']=int(eligible(r['title']))
 r['id']=i
csvout('network.csv',list(network.values()))
ss=[]
for i,doi in enumerate(load('seeds.json')):
 r=load(f's2_{i}.json')
 assert doi.lower()==r['externalIds']['DOI'].lower(),doi
 ss.append(dict(index=i,url='https://doi.org/'+doi,title=r['title'],year=r['year'],n_cited_by_found=len(r.get('citations')or[]),n_refs_found=len(r.get('references')or[]),oa_url=(r.get('openAccessPdf')or{}).get('url','')))
csvout('seeds.csv',ss)
queries=[dict(group=i+1,kind=g['tag'],q=q)for i,g in enumerate(load('search.json'))for q in g['q']]
csvout('queries.csv',queries)
print('queries',len(queries),'seeds',len(ss),'authors',len(list(D.glob('au_*.json'))),'network',len(network),'hit_RE',sum(r['re_key']for r in network.values()),'RE_new_index',sum(r['re_key']and not r['prior_idx']for r in network.values()))
from zipfile import ZipFile
import xml.etree.ElementTree as ET
with ZipFile(Path('round9/w10/supp')/'4436_mmc1.docx')as z:
 t=ET.fromstring(z.read('word/document.xml'))
 ps=[''.join(y.text or '' for y in p.findall('.//{*}t'))for p in t.findall('.//{*}body/{*}p')]
 rows=[[''.join(y.text or '' for y in c.findall('.//{*}t'))for c in row.findall('./{*}tc')]for row in t.findall('.//{*}tbl')[0].findall('./{*}tr')]
prev={
'round5/light/CN100560774C.pdf':'86abf73978bf0c66884dbde8bca40bf1a2af5def957dae7044617f24debfe91c',
'round9/light/Li08.pdf':'9e1b9b4068027274790d289e2b530481767da6769cdb6217e8c9a72c9fda00cd',
'round3/light/CN1900347A.pdf':'ec142a03bfa3c05c22b97239decc60a7958ea355dcf1108c5d0e85c228b03289',
'round4/light/CN100398687C.pdf':'7746b6b98ed925dd493d4c346749ab184c32dd69c46195ec279af1d3af2e68d7',
'round3/light/SmCo1.gif':'1b23b91a099a023753500274acf992cdf4ca28b749382f918b5202a788e36ffa',
'round3/light/SmCo2.gif':'35f42b35750f8c2b63fb7bb63388a0ed408cd08c1f1eaaf950e544e8ca5fb79e',
'round9/w10/supp/4436_mmc1.docx':'b407f6d27a0e8ec3cc5e59b1bb8166e6b40e96d0eebd92b45a08dd6b4f09c088',
'round9/w10/supp/extracted.csv':'7f4fe35f233b426d451cb4b63e847ff7edec6e018a14b10af16a7fe26bad7726'}
for f,s in prev.items():assert sha(f)==s,f
csvout('previous.csv',[dict(path=f,sha256=s)for f,s in prev.items()])
li_url='https://mmp.iphy.ac.cn/UpLoadFile/2010012011064873499.pdf'
def priorpat(k,roundno):
 path=f'round{roundno}/light/{k}.pdf'
 return json.loads(Path(path+'.meta.json').read_text('utf8'))['source']
tb_url=priorpat('CN1900347A',3)
sm_url=priorpat('CN100398687C',4)
litab=[
 ('Y',2,633,694,1035,1060),('La',5,477,540,712,771),('Ce',1,'',538,675,800),
 ('Pr',5,509,585,806,826),('Nd',2,525,593,839,859),('Sm',1,529,555,842,885),
 ('Gd',2,585,657,949,971),('Tb',3,612,674,973,1001),('Dy',3,635,708,998,1031),
 ('Ho',3,649,707,1035,1055),('Er',5,663,722,1056,1079)]
assert '10.1016/j.jnoncrysol.2007.08.022'in ps[132]
xu121={r[0]:(k,int(r[-3]))for k,r in enumerate(rows,1)if r[-1]=='[121]'}
xu_all=read('round9/w10/supp/extracted.csv')
assert xu121=={r['formula']:(int(r['row']),int(r['diameter']))for r in xu_all if r['index']=='4436'and r['ref']=='[121]'}
assert len(xu121)==7
out=[]
for i,(el,d,g,x,m,l)in enumerate(litab,1):
 f=el+'55Al25Co20'
 xrow,xd=xu121.get(f,('',''))
 rawformula='Nd55Al25Co22' if el=='Nd'else f
 if xd:assert xd==d
 out.append(dict(**overlap(f),li_table_row=i,li_as_printed=rawformula,total_printed=total(rawformula),li_dc_table=d,Tg_K=g,Tx_K=x,Tm_K=m,Tl_K=l,xu_row=xrow,xu_mm=xd,li_qualifier=('partial at 1 mm; author dc <=1 mm'if el in ['Ce','Sm']else 'Fig. 1 and p.1083 Co20'if el=='Nd'else 'critical diameter as tabulated'),li_url=li_url+'#page=3'))
assert set(xu121)=={r['formula']for r in out if r['xu_row']}
assert all(r['masked762']or r['old_day']or r['old_night']or r['strict9'] for r in out)
csvout('li_xu.csv',out)
sm=[r for r in xu_all if r['system']=='Al-Co-Sm']
assert {r['index']:r['diameter']for r in sm}=={'2310':'4','3579':'4','3878':'4','4436':'1'}
csvout('sm_secondary.csv',sm)
f='Sm55Al25Co20'
p='Ar, arc + induction quartz, Ar pressure into Cu'
comparisons=[
 dict(source='CN100398687C',url=sm_url+'#page=7',locator='p. 7 Table 1 example 10; note 1, pp. 5–6, Fig. 1 p. 8',process='Ar + Ti, arc, water-cooled Cu suction',reported_mm='2',category='explicit critical diameter, no XRD for this row',Tg=563,Tx=608,Tm=879,Tl=933,DSC_K_min=10),
 dict(source='Guo_Scripta',url=ss[23]['url'],locator='abstract and Fig. 1 bottom, Fig. 2b',process='rod, details unavailable in abstract',reported_mm='2',category='amorphous at 2; Fig 2b assignment tentative',Tg=556,Tx=625,Tm=861,Tl=889,DSC_K_min=''),
 dict(source='Guo_JAC',url=ss[0]['url'],locator='Experimental, Results Fig. 1, Fig. 2',process=p,reported_mm='3,4,5',category='3/4 reported glassy, 5 partly crystalline; >=4, <5 under monotonicity',Tg=556,Tx=625,Tm=861,Tl=896,DSC_K_min=20),
 dict(source='Guo_Intermetallics',url=ss[7]['url'],locator='Experimental; Fig. 1 bottom, Fig. 2a',process=p,reported_mm='4',category='abstract says up to 4 mm, 3 mm is quaternary; possible overlap',Tg=557,Tx=625,Tm=861,Tl=895,DSC_K_min=20),
 dict(source='Li',url=li_url+'#page=5',locator='p. 1081 Table 2, Fig. 1 bottom, p. 1083 first paragraph and below Table 2 mention',process='Ar + Ti, arc, Cu suction',reported_mm='1',category='partial at 1 mm, text dc <=1 mm; table 1 mm not exact',Tg=529,Tx=555,Tm=842,Tl=885,DSC_K_min=10),
 dict(source='Guo_Dissertation',url='https://www.dissertationtopic.net/doc/1651061',locator='indexed abstract; contents sections 3.2 and 3.3 pp. 60-70',process='Cu suction as indexed, conflicts with JAC pressure',reported_mm='2,4',category='text abstract only, same group; possible overlap with Scripta and JAC',Tg='',Tx='',Tm='',Tl='',DSC_K_min='')]
csvout('sm_primary.csv',[dict(formula=f,**r)for r in comparisons])
tb=[
 ('Tb56Co20Al24','3',609,669,1010,1051),
 ('Tb60Co20Al20','',610,665,1017,1060),
 ('Tb50Co25Al25','',615,670,1020,1065),
 ('Tb70Co20Al10','',605,660,1003,1044)]
csvout('tb.csv',[dict(example=i,formula=f,sample_mm=d,Tg_K=g,Tx_K=x,Tm_K=m,Tl_K=l,condition='nearly amorphous by XRD'if d else 'casting method shared; no individual diameter or XRD',url=tb_url+'#page=6')for i,(f,d,g,x,m,l)in enumerate(tb,1)])
ndsheet=[f'Nd{60-x}Co{15+x}Al25'for x in (0,2,5,8,11)]
r=load('oaL0.json')
assert 'sheet alloys'in r['abstract_inverted_index']or'sheet'in r['abstract_inverted_index']
csvout('nd_sheet.csv',[dict(system=system(f),formula=f,geometry='sheet',process='Ar arc; Cu mould suction; XRD DSC',Dmax_mm='',url=ss[44]['url'],locator='p. 82 abstract')for f in ndsheet])
gd=[v for v in day if v['Система']=='Al-Fe-Gd']
assert len(gd)==3
g=load("gdFe09.json")
gdabs=' '.join(t for _,t in sorted((j,t)for t,a in g['abstract_inverted_index'].items()for j in a))
assert all(v['Состав, ат.%']in gdabs for v in gd)
csvout('gd.csv',[dict(**v,independent_new_composition='no',theory_2009_metadata=g['id'])for v in gd])
check=sorted(set([r['formula'] for r in out]+[r[0]for r in tb]+[r['Состав, ат.%']for r in gd]+ndsheet+['Sm50Al30Co20','Sm56Al26Co18','Sm52Al24Co24','Sm54Al23Co23']+[r['cast_nominal']for r in read('round9/w07/rare/family_37443050.csv')]))
assert all(len(chem(f))==3 and total(f)==100 for f in check)
csvout('crosswalk.csv',[overlap(f)for f in check])
f=tb[0][0];c=overlap(f)
assert not any(c[k]for k in ['masked762','strict9','old_ag_p_pt','old_day','old_night','old_raw','earlier_proxy'])
record=dict(system=system(f),formula=f,kind='sample',Dmm='3',url=tb_url+'#page=5',locator='CN1900347A, PDF p. 5 example 1, p. 6 Table 1 row 1, p. 7 Fig. 2 lower XRD, p. 8 Fig. 3.',note='Стержень Ø3 мм по примеру 1. Авторы называют состояние почти полностью аморфным. На дифрактограмме виден узкий максимум около 33–34°. Tg 609 K и Tx 669 K. Общий тезис о ≥3 мм для семейства нельзя переносить на полную аморфность этого образца. Только фактический размер.',protocol='CN1900347A_Ar_Ti_arc_watercooled_Cu_suction',asset='CN1900347A_7.jpg',earlier_proxy=c['earlier_proxy'])
assert list(record)==list(read('round9/w10/maps/reserve.csv')[0])
csvout('reserve.csv',[record])
map_text=['Sm50Al25Co25','Sm58Al21Co21','Sm54Al19.8Co26.2','Sm54Al27.3Co18.2','Sm52Al26.2Co21.8']
smmap=[]
for f,r in zip(map_text,read('round9/w07/rare/family_37443050.csv')):
 smmap.append(dict(example=r['example'],map_figure1=f,map_total=total(f),table1=r['table_formula'],casting_text=r['cast_nominal'],xrd_conflict=r['XRD_conflict'],sample_mm=r['rod_test_mm'],Dmax=''))
assert [r['example']for r in smmap if r['map_total']!=100]==['4']
csvout('sm_map.csv',smmap)
gdmm=[float(r['Численный Dmax, мм'])for r in gd]
assert len(gdmm)==3 and sum(a!=b for a,b in itertools.combinations(gdmm,2))==2
assert all(n['formula'] for n in out)
jsout('audit.json',dict(excluded=762,strict_rows=len(strict),strict_n=len(strict9),day=len(day),night=len(night),raw=len(raw),priorfiles=len(priorfiles),network=len(network),seeds=len(ss),queried=len(queries),downloaded=len(links),nd_sheet=5,tb_sample=1,additional_numerical_complete_series=0,new_compositions=1))
from PIL import Image
import numpy as np
def profile(fn,box,cut):
 left,right,top,bottom=box
 im=np.array(Image.open(fn).convert('L'),dtype=float)
 a=np.maximum(0,244-im[top:bottom,left:right+1])
 a[:cut[1]-top,cut[0]-left:]=0 # avoid the formula or diameter label
 return np.arange(top,bottom)@a/np.maximum(a.sum(axis=0),1.)
profs={
 'Guo_Inter_control_quaternary':profile(D/'Thermal_gr1.jpg',(20,363,135,196),(166,156)),
 'Guo_JAC_3mm':profile('round3/light/SmCo1.gif',(20,304,162,211),(252,184)),
 'Guo_JAC_4mm':profile('round3/light/SmCo1.gif',(20,304,118,161),(252,137)),
 'Guo_Inter_4mm':profile(D/'Thermal_gr1.jpg',(20,363,197,250),(172,211)),
 'Guo_Script_2mm':profile(D/'Frag_gr1.jpg',(14,225,138,161),(145,148))}
def compare(a,b,low,high,offset=0,detrend=True):
 t=np.arange(low,high,.25)
 def interp(y,delta):
  f=np.interp(t+delta,np.linspace(10,80,len(y)),y)
  if not detrend:return f
  kernel=np.exp(-.5*(np.arange(-8,9)/2.0)**2)
  return (f-np.convolve(f,kernel/kernel.sum(),mode='same'))[8:-8]
 return np.corrcoef(interp(a,0),interp(b,offset))[0,1]
pairs=[]
for (n1,a),(n2,b) in itertools.combinations(profs.items(),2):
 for low,high in [(13,75),(15,45),(45,75)]:
  vals=[(compare(a,b,low,high,d),d)for d in np.arange(-.5,.5001,.05)]
  best,d=max(vals)
  pairs.append(dict(plot_a=n1,plot_b=n2,deg_from=low,deg_to=high,raw_r0=round(compare(a,b,low,high,detrend=False),4),hf_r0=round(compare(a,b,low,high),4),hf_peak=round(best,4),shift_deg=round(d,3)))
csvout('xrd_similarity.csv',pairs)
stats=[]
for n1,n2 in [('Guo_JAC_3mm','Guo_JAC_4mm'),('Guo_Inter_control_quaternary','Guo_Inter_4mm')]:
 a,b=profs[n1],profs[n2]
 keep=(np.linspace(10,80,len(a))>=15)&(np.linspace(10,80,len(a))<=75)
 diff=(a-b)[keep]
 delta=np.median(diff)
 # First and second differences compare the small local fluctuations.
 def corr(x,y):return round(float(np.corrcoef(x,y)[0,1]),4)
 stats.append(dict(a=n1,b=n2,n_columns=int(sum(keep)),median_y_offset_px=round(float(delta),3),median_absolute_deviation_px=round(float(np.median(np.abs(diff-delta))),3),first_diff_r=corr(np.diff(a[keep]),np.diff(b[keep])),second_diff_r=corr(np.diff(a[keep],n=2),np.diff(b[keep],n=2))))
csvout('xrd_native.csv',stats)
evidence=[
 ('round9/light/Li08.pdf',li_url,[(3,'p. 1081 §2, Table 2','Arc melting, Ti getter, Ar and suction into copper moulds. Sm is present. Nd Co22 in Table 2 is inconsistent with the 100 at.% formula.'),
 (4,'p. 1082 §3.1, Fig. 1','Two exceptions to the amorphous structure. Bottom traces are Ce and Sm. Nd nominal Co20, unlike Table 2.'),
 (5,'p. 1083 §3.1','Ce and Sm show partial vitrification at 1 mm, limit given as dc <= 1 mm.')]),
 ('round4/light/CN100398687C.pdf',sm_url,[(5,'Method and figure captions','Ti-gettered Ar arc melting and suction into water-cooled copper. Fig. 1 covers examples 1, 2, 3, 9.'),(6,'Example 4–11','The casting method refers back to example 1.'),
 (7,'Table 1, row 10 and note 1','Sm55Al25Co20 critical under these conditions, 2 mm, Tg/Tx/Tm/Tl 563/608/879/933 K.'),
 (8,'Figure 1','The plotted XRD curves identify four quaternary samples. No direct XRD of row 10.')]),
 ('round5/light/CN100560774C.pdf',priorpat('CN100560774C',5),[(21,'Figure 1, legend','No diameter scale. Label 4 sums to 99.5 at.%.')]),
 ('round3/light/CN1900347A.pdf',tb_url,[(5,'Example 1','Tb56Co20Al24, 3 mm, Ti getter, Ar, arc melting and suction into water-cooled copper. Nearly fully amorphous.'),
 (6,'Table 1','Examples 1–4 ternary. No diameter column.'),
 (7,'Figures 1–2','Fig. 1 is dark. The lower XRD trace of Fig. 2 is the ternary and has a distinct narrow feature at 33–34 degrees.'),
 (8,'Figure 3','DSC, lower curve is the ternary. No Dmax.')]),
 ('round9/w11/lanthanides/CN1294289C.pdf',links['CN1294289C.pdf'],[(6,'Procedure','Arc under Ar with Ti, suction into water-cooled copper.'),
 (7,'Table 1, rows 1–15','No ternary examples. Rows 2, 3 and 10 with Fe also have Cu and Ni.'),
 (8,'Table 1, rows 16–19','No ternary examples. Dc is defined in the notes but not a data column.')])]
blocks=[]
for path,url,pgs in evidence:
 with pm.open(path)as doc:
  for page,label,note in pgs:
   p=doc[page-1]
   render='SmMap.jpg'if path.endswith('560774C.pdf')else f'{Path(path).stem}_{page}.jpg'
   assert (D/render).is_file()
   blocks.append(dict(source=path,url=url+'#page='+str(page),page=page,locator=label,render=render,doc_sha256=sha(path),image_sha256=sha(D/render),method='manual visual check',note=note))
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
jsout('extraction.json',dict(purpose='Selected visual evidence only, not full-document transcription',documents=len(evidence),reviewed_pages=len(blocks),tool='PyMuPDF',local=True,external_ocr=False,proof='blocks.jsonl'))
(D/'document.md').write_text('# Locators for the selected PDF pages\n\nEach record summarizes a visual reading.\n\n'+'\n\n'.join(f"### [{Path(b['source']).stem}, p. {b['page']}]({b['url']}) · [{b['locator']}]({b['render']})\n\n{b['note']}"for b in blocks)+'\n',encoding='utf8')
native_ctrl=[
 ('JAC 3／4',profs['Guo_JAC_3mm'],profs['Guo_JAC_4mm']),
 ('Intermetallics 3／4',profs['Guo_Inter_control_quaternary'],profs['Guo_Inter_4mm']),
 ('Scripta Gd／Sm',profile(D/'Frag_gr1.jpg',(14,225,119,138),(145,129)),profs['Guo_Script_2mm']),
 ('JAC 5／4',profile('round3/light/SmCo1.gif',(20,304,70,117),(248,97)),profs['Guo_JAC_4mm'])]
controls=[]
for name,a,b in native_ctrl:
 ind=np.linspace(10,80,len(a))
 k=(ind>=15)&(ind<=75)
 sa,sb=np.diff(a[k]),np.diff(b[k])
 controls.append(dict(labels=name,n=len(sa),corr_zero=corr(sa,sb),corr_minus_1=corr(sa[1:],sb[:-1]),corr_plus_1=corr(sa[:-1],sb[1:])))
csvout('xrd_controls.csv',controls)
# Pixel first-difference comparison, for visual review only.
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="690" viewBox="0 0 1100 690" font-family="Segoe UI,Arial,sans-serif">',
 '<rect width="1100" height="690" fill="#fcfcfb"/>',
 '<text x="42" y="42" font-size="23" font-weight="600" fill="#122d43">Совпадение мелких деталей на опубликованных рентгенограммах</text>',
 '<text x="42" y="70" font-size="16" fill="#465869">Изменение положения кривой между соседними столбцами, пиксели. Сопоставлен участок без легенды.</text>']
for i,(name,a,b) in enumerate(native_ctrl):
 lab=['J. Alloys Compd., Sm55Al25Co20, 3 и 4 мм','Intermetallics, Sm55Al25Cu10Co10 (3 мм) и Sm55Al25Co20 (4 мм)','Scripta Materialia, Gd55Al25Co20 и Sm55Al25Co20','J. Alloys Compd., Sm55Al25Co20, 5 и 4 мм'][i]
 base=163+137*i
 svg.append(f'<text x="42" y="{base-56}" font-size="16" font-weight="600" fill="#122d43">{lab}</text>')
 svg.append(f'<text x="1060" y="{base-56}" text-anchor="end" font-size="15" fill="#122d43">r (15°–75°) = {controls[i]["corr_zero"]:.3f}</text>')
 t=np.linspace(10,80,len(a));t=(t[1:]+t[:-1])/2;keep=(t>=44)&(t<=60)
 for ang in range(44,61,4):
  x=65+(ang-44)*61
  svg.append(f'<path d="M {x} {base-43} v 86" stroke="#dce1e6"/>')
  if i==3:svg.append(f'<text x="{x}" y="{base+67}" text-anchor="middle" font-size="14" fill="#425365">{ang}°</text>')
 svg.append(f'<path d="M 65 {base} h 976" stroke="#b6bfcb"/>')
 diff=[-np.diff(w)[keep]for w in [a,b]]
 peak=max(abs(np.hstack(diff)))
 svg.append(f'<text x="50" y="{base-37}" text-anchor="end" font-size="12" fill="#55697a">{peak:.1f}</text>')
 svg.append(f'<text x="50" y="{base+42}" text-anchor="end" font-size="12" fill="#55697a">−{peak:.1f}</text>')
 for q,y in enumerate(diff):
  pts=' '.join(f'{65+61*(u-44):.2f},{base-v*41/peak:.2f}'for u,v in zip(t[keep],y))
  c,w=[('#08658c',3.2),('#d56b20',1.8)][q]
  svg.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round"/>')
svg.append('<text x="42" y="675" font-size="14" fill="#08658c">Первый образец</text><text x="200" y="675" font-size="14" fill="#b24e0e">Второй образец</text><text x="475" y="675" font-size="14" fill="#465869">Угол 2θ</text><text x="1050" y="675" text-anchor="end" font-size="14" fill="#465869">Сравнение рисунков. Исходных данных нет.</text></svg>')
(D/'xrd_comparison.svg').write_text('\n'.join(svg),encoding='utf8')
with pm.open(D/'xrd_comparison.svg')as d:d[0].get_pixmap().save(str(D/'preview.png'))

