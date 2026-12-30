"""Offline audit. Reads frozen catalog inputs. Writes only beside this script."""
from pathlib import Path
from decimal import Decimal
import json,csv,hashlib,sys,re
D=Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
import pymupdf as pm
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
import pathlib,os
os.chdir(B)
def js(name,obj):(D/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def load(name):return json.loads((D/name).read_text(encoding='utf-8-sig'))
import csv,collections,re,hashlib,json
def read(f,d=','):
 with open(f,encoding='utf-8-sig',newline='')as r:return list(csv.DictReader(r,delimiter=d))
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
mask=set(pathlib.Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
mask|={r['system']for r in read('round8/light/excluded.csv')}
mask|={r['Система']for r in read('round8/Резерв.csv',';')}
priors=[pathlib.Path('round9/light/reserve.csv'),pathlib.Path('round9/transition/reserve.csv')]+list(pathlib.Path('round9').glob('w0[2345678]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}


import pymupdf as pm

loc={'M204':'round6/light/mmp204.pdf','S21':'round9/w08/cross/extra/Shao21.pdf','Li08':'round9/light/Li08.pdf','Z12':'round3/light/Ho–Al–Co bulk metallic glass.pdf'}

import pymupdf as pm
def pt(x):
 return re.sub(r'\s+',' ',x.replace('\xad\n','').replace('\xad','').replace('−','-').replace('ﬀ','ff').replace('ﬁ','fi').replace('ﬃ','ffi').replace('ﬂ','fl'))
def pagesof(f):
 with pm.open(f)as z:
  return [pt(p.get_text())for p in z]
def getdoi(t):
 v=re.findall(r'10\.[1-9]\d{3,6}[\/][\w\.\-]+',t)
 return v[0].rstrip('.')if v else ''
def matchx(t,pat,pre=23,after=43,n=4):
 return [t[max(0,r.start()-pre):r.end()+after]for r in list(re.finditer(pat,t))[:n]]
def corpus(f):
 pg=pagesof(f)
 return pg,getdoi(pg[0]),re.split(r'\bReferences\b',' '.join(pg))[0]
def chem(z):
 z=''.join(z.split())
 seq=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',z)
 if ''.join(k+n for k,n in seq)!=z:return ()
 return tuple(sorted((k,Decimal(n)) for k,n in seq))
def system(z):return '-'.join(i for i,n in chem(z))
def total(z):return sum(n for i,n in chem(z))
files=[Path('round9/Резерв_01.csv')]+[Path('round9/w0'+str(i)+'/Резерв_0'+str(i)+'.csv') for i in range(2,9)]
night=[v for f in files for v in read(f,';')]
assert len(night)==51
previous=read('round8/Резерв.csv',';')+night
previous_ids={chem(v['Состав, ат.%'])for v in previous}
previous_ids|={chem(v['formula'])for f in priors for v in read(f)if v.get('formula')}
cohort=read('round9/catalog/leads.csv')
proxies=read('data/bulk.csv')
def catalog(f):
 a=[r['source']+' '+str(r['row']) for r in cohort if r['system']==system(f)and chem(r['formula'])==chem(f)]
 b=[v['source']+' '+v['source_row']for v in proxies if v['system_bulk']==system(f)and chem(v['formula'])==chem(f)]
 return '|'.join(a+b)

ini=set(Path('round8/mining/excluded.txt').read_text('utf-8-sig').split())
assert len(ini)==762 and len(mask)==796
earlier=read('round3/light/primary.tsv','\t')
assert any('Ho55Al25Co20'in str(r)and 'Zhang12Ho'in str(r)for r in earlier)
url={
'M204':'https://mmp.iphy.ac.cn/UpLoadFile/2012061410425973499.pdf',
'Li08':'https://mmp.iphy.ac.cn/UpLoadFile/2010012011064873499.pdf',
'Z12':'https://doi.org/10.1016/j.jmmm.2012.07.018',
'S21':'https://smse.seu.edu.cn/_upload/article/files/a7/62/29e3f9214a4cb6891a65c759960c/1da9194b-a649-4356-b2ac-2fe445a996a9.pdf'}
frozen={'M204':'15989a29f00e8c2017c896317383d9811b5223fb3d3137e98f05c090b76dd040','Li08':'9e1b9b4068027274790d289e2b530481767da6769cdb6217e8c9a72c9fda00cd','Z12':'ecc9dc85d02d9a6cebf7fdb2c02444c8fbc417369d3d961e9998bf306f7c50ef','S21':'edfa5b04459a296bba2890e388a1357168b67f8162bffe84ee48c4b5fa3548cf'}
assert {n:sha(Path(p)) for n,p in loc.items()}==frozen
write('prior_sources.csv',[dict(key=n,local=p,url=url[n],sha256=frozen[n])for n,p in loc.items()])
log=[json.loads(l)for l in (D/'download.jsonl').read_text('utf8').splitlines()]
urls={v['name']:v['url']for v in log if v['status']=='ok'}
url.update({n[:-4]:u for n,u in urls.items()if n.endswith('.pdf')})
def priorcheck(f):
 assert len(chem(f))==3 and total(f)==100 and system(f)not in ini
 assert chem(f)not in previous_ids
 assert all(f not in str(r)for r in earlier)
 return catalog(f)
tp=pagesof(loc['M204'])[2].replace(' ','').replace('-','')
assert all(s in tp for s in ['Tm60Al20Co20','Tm56Co20Al24','Tm56Al20Co24','withdiametersof3,3and5mm','65368128','67171342'])
assert 'Tm56Co20Al24'in pagesof(D/'Huo17.pdf')[11].replace(' ','') and 'Tm56Al20Co24'in pagesof(D/'Huo17.pdf')[11].replace(' ','')
ep=pagesof(D/'M215.pdf')
assert 'Er60Ni20Al20-xGdx'in ep[0]and 'cylindrical rod of 1 mm'in ep[0] and 'Er60Ni20Al20'in ep[2]
assert 'Er60Ni20Al17Gd3'in ep[1] and '50%' in ep[1]
from zipfile import ZipFile
from xml.etree import ElementTree as ET
with ZipFile(D/'ShaoSI.docx') as z:
 root=ET.fromstring(z.read('word/document.xml'))
 tab=[[''.join(t.text or ''for t in c.findall('.//{*}t'))for c in row.findall('.//{*}tc')]for row in root.findall('.//{*}tbl')[0].findall('.//{*}tr')]
 assert ['Tb54Ni20Al26','604','662'] in tab and ['Dy55Co20Al22Si3','636','694']in tab
sp=pagesof(D/'L060.pdf')
assert 'BMG rods with a diameter of 2 mm and height of 4 mm'in sp[1]
assert all('Tb54Ni20Al26' in s for s in sp[2:4])
assert 'DySi1' in pagesof(D/'LuoSI.pdf')[1]
res=[]
for key,formula,diameter,page,ref,note in [
 ('M204','Tm60Al20Co20',3,3,'J.T. Huo et al., DOI 10.1016/j.jnoncrysol.2012.05.008, p. 1717 §§2–3, Fig. 1a,b and Table 1 row 1.','Дуговая плавка в аргоне с титановым геттером, переплав и всасывание в медную форму. Цилиндр Ø3 мм. РСА Cu Kα, только широкие гало. По ДСК 20 К/мин Tg 653 К, Tx 681 К. На графике Tm60Co20Al20 совпадает с записью в тексте. Критический диаметр не указан.'),
 ('M215','Er60Ni20Al20',1,1,'J.T. Huo et al., DOI 10.1016/j.jnoncrysol.2011.10.019, p. 637 §2 x=0, p. 639 Fig. 3 and Fig. 5. Cf. p. 638 Fig. 1 for x=3.','Дуговая плавка в аргоне с титановым геттером, переплав и всасывание в медную форму. По §2 для x=0,1,2,3 получены цилиндры Ø1 мм. У x=0 есть собственные кривые теплоёмкости и намагниченности. На рис. 1 РСА и ПЭМ, а также оценка аморфной доли около 50% относятся только к четверному x=3. Аморфность x=0 отдельно не установлена. Нет границы Dmax.'),
 ('L060','Tb54Ni20Al26',2,3,'L.L. Shao et al., DOI 10.1016/j.scriptamat.2022.115017, p. 2 methods, p. 3 Fig. 2g–i, p. 4 Fig. 3c. Supplement Figs. S1, S2 and Table S1.','Цилиндр Ø2 мм, высота 4 мм для сжатия. РСА и ДСК конкретного состава в приложении, Tg 604 К, Tx 662 К при 20 К/мин. Видны широкие гало. Диаметр исходного слитка неизвестен. Литьё в медную форму явно названо только для состава с Dy и его вариантов, для Tb протокол не уточнён. Диаметр испытанного образца без верхней или нижней границы Dmax.')]:
 tag=priorcheck(formula)
 res.append(dict(system=system(formula),formula=formula,kind='sample',Dmm=diameter,url=url[key]+f'#page={page}',locator=ref,note=note,protocol='Shao2023_compression_unknown_casting'if key=='L060'else 'Huo2012_'+key+'_Ar_Ti_arc_Cu_suction',asset=f'{key}_{page}.jpg',earlier_proxy=tag))
assert list(res[0])==list(read('round9/w08/ni/reserve.csv')[0])
write('reserve.csv',res)
write('uncertain.csv',[dict(observation='Huo2012_Tm_second',system='Al-Co-Tm',candidate_text='Tm56Al20Co24',candidate_fig='Tm56Co20Al24',kind='sample',sample_mm=3,Tg_K=671,Tx_K=713,source=url['M204']+'#page=3',locator='1717 §§2–3, Fig. 1 caption vs. labels Fig. 1a,b and Table 1',later=url['Huo17']+'#page=12',later_locator='176409-12 Fig. 21 vs. caption, 176409-14 §3.2.2.3 vs. Figs. 25–26',excluded=True)])
assert all(chem(x)not in previous_ids for x in ('Tm56Al20Co24','Tm56Co20Al24'))
print('samples',[(r['formula'],r['earlier_proxy'])for r in res])

