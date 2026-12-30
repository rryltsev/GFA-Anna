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
priors=[pathlib.Path('round9/light/reserve.csv'),pathlib.Path('round9/transition/reserve.csv')]+list(pathlib.Path('round9').glob('w0[234567]/*/reserve.csv'))
for p in priors:mask|={r['system']for r in read(p)if r.get('system')}


import pymupdf as pm
data={'TaA':'round4/light/CN102094157A.pdf','TaB':'round4/transition/CN102094157B.pdf','TaM':'round3/transition/TaNiCo.pdf','AgY':'round3/transition/Yuan11CN.pdf'}

initial=set(Path('round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
assert len(initial)==762 and len(mask)==796
assert 'Co-Ni-Ta'not in initial and 'Ag-Nb-Ni'not in initial
def chem(z):
 z=''.join(z.split())
 seq=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',z)
 if ''.join(k+n for k,n in seq)!=z:return ()
 return tuple(sorted((k,Decimal(n)) for k,n in seq))
def system(z):return '-'.join(i for i,n in chem(z))
def total(z):return sum(n for i,n in chem(z))
frozen={}
for k,v in data.items(): frozen[k]=sha(Path(v))
assert frozen==dict(TaA='54f19854ca5029f802592bc6d25de8b881300f3d47b5dca1d03058329b66f714',TaB='1ca1bbac7baea2d4b54ae6ab360ff41abd95d809d71b61e345c9067fc49a2f08',TaM='707904dd45042adf8e90dd230d6b29e51c95d3cb8cb937d621cb99342cd55d19',AgY='228c8c4a50b66f3a1e3335ad62f9eff97e8060cb138589d4dd96c9ae3da89a05')
links={'TaM':'https://mmp.iphy.ac.cn/UpLoadFile/2011032909174573499.pdf','AgY':'https://www.ams.org.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=19910'}
pmeta={'TaA':'round4/light/CN102094157A.html','TaB':'round4/transition/CN102094157B_zh.html','CN1982495A':'round8/mining/CN1982495A.html'}
family={}
for k,f in pmeta.items():
 t=Path(f).read_text('utf8')
 family[k]=re.search(r'<h1>Family</h1>\s*<h2>ID=(\d+)',t)[1]
 links[k]=re.search(r'https://patentimages[^<"\s]*?pdf',t)[0]
assert family['TaA']==family['TaB']=='44127423'and family['CN1982495A']=='38165331'
write('prior_sources.csv',[dict(key=k,url=links[k],local=f,sha256=frozen[k],patent_family=family.get(k,''))for k,f in data.items()])
# No inference of alloy limits from these sample diameters.
# CN102094157B PDF p.5 example 1 and p.6 §0053, same table in A.
pat=[
 (1,'Ta42Ni40Co18',2,983,1023,40),
 (4,'Ta42Ni38Co20',2,993,1023,30),
 (5,'Ta42Ni42Co16',1,998,1038,40),
 (6,'Ta42Ni36Co22',1,1005,1035,30),
 (7,'Ta42Ni34Co24',1,1000,1032,32),
 (8,'Ta42Ni32Co26',1,1002,1028,26),
 (9,'Ta44Ni38Co18',1,996,1028,32),
 (10,'Ta46Ni36Co18',1,991,1027,36),
 (11,'Ta48Ni34Co18',1,985,1019,34),
 (12,'Ta50Ni32Co18',1,980,1015,35)]
# Meng p.1788. Thermal properties Table 1 at 10 K/min. Fig. 1 for rods separate.
paper=[('Ta42Ni42Co16',998,1038),('Ta42Ni40Co18',993,1032),('Ta42Ni38Co20',1003,1038),('Ta42Ni36Co22',1005,1035),('Ta46Ni36Co18',991,1027),('Ta50Ni32Co18',980,1015)]
pmap={f:(i,a,b)for i,(f,a,b)in enumerate(paper,1)}
# Individual experiments in article, based on Fig. 1a and text.
xrd={'Ta42Ni42Co16':'crystalline peaks','Ta42Ni40Co18':'halo only','Ta42Ni38Co20':'crystalline peaks'}
files=[Path('round9/Резерв_01.csv')]+[Path('round9/w0'+str(i)+'/Резерв_0'+str(i)+'.csv') for i in range(2,8)]
night=[v for f in files for v in read(f,';')]
assert len(night)==44
previous=read('round8/Резерв.csv',';')+night
previous_ids={chem(v['Состав, ат.%'])for v in previous}
previous_ids|={chem(v['formula'])for f in priors for v in read(f)if v.get('formula')}
cohort=read('round9/catalog/leads.csv')
proxies=read('data/bulk.csv')
def catalog(f):
 a=[r['source']+' '+str(r['row']) for r in cohort if r['system']==system(f)and chem(r['formula'])==chem(f)]
 b=[v['source']+' '+v['source_row']for v in proxies if v['system_bulk']==system(f)and chem(v['formula'])==chem(f)]
 return '|'.join(a+b)
cross=[];res=[]
for i,f,d,tg,tx,delta in pat:
 assert total(f)==100 and system(f)=='Co-Ni-Ta' and tx-tg==delta
 r,u,v=pmap.get(f,('','',''))
 status='same nominal, same rod size'if i==1 else 'crystals at same size in article' if i==4 else 'article tests larger rod with crystals'if i==5 else 'no rod test for formula in article'
 c=catalog(f)
 cross.append(dict(example=i,formula=f,sample_mm=d,patent_Tg_K=tg,patent_Tx_K=tx,patent_delta_K=delta,patent_XRD='Fig.1 bottom'if i==1 else 'not shown',article_rod_mm=2 if f in xrd else '',article_XRD=xrd.get(f,''),article_rod_Tg_K=983 if i==1 else '',article_rod_Tx_K=1023 if i==1 else '',article_Table1_row=r,article_Tg_K=u,article_Tx_K=v,article_Fig2_ribbon=bool(r and r<=4),same_Table1_TgTx=(u,v)==(tg,tx)if r else '',relation=status,previous_reserve=chem(f)in previous_ids,proxy=c))
 if chem(f)in previous_ids:continue
 note='Диаметр образца. По §0051 применена методика №1, дуговая плавка в очищенном титаном Ar, всасывание в водоохлаждаемую медную форму. §0014 допускает от 50 об.% аморфной фазы. Индивидуальная XRD не показана, данных о предельном диаметре нет.'
 if r:note+=' Совпадение Tg и Tx со строкой '+str(r)+' табл. 1 статьи Meng. '+('На рис. 2 приведена лента.'if r<=4 else 'Геометрия для этой строки статьи не подтверждена.')
 res.append(dict(system=system(f),formula=f,kind='sample',Dmm=d,url=links['TaB']+'#page=6',locator=f'Meng et al., CN102094157B p. 6 §§0049–0053 Table 1 example {i}, cf. p. 4 §§0013–0014, p. 5 §§0027–0036. Tg {tg} K, Tx {tx} K, ΔT {delta} K at 10 K/min.',note=note,protocol='CN102094157_Meng_Ar_arc_water_cooled_Cu_suction',asset='TaB_6.jpg',earlier_proxy=c))
assert [r['example']for r in cross if r['same_Table1_TgTx']]==[5,6,10,12]
assert len(res)==7 and len({r['formula']for r in res})==7 and set(r['Dmm']for r in res)=={1}
assert list(res[0])==list(read('round9/w07/rare/reserve.csv')[0])
assert [r['formula']for r in res if r['earlier_proxy']]==['Ta42Ni36Co22']
write('Meng_crosscheck.csv',cross)
write('reserve.csv',res)
print('reserve',len(res),'samples, none critical. Earlier proxies:',[(v['formula'],v['earlier_proxy'])for v in res if v['earlier_proxy']])

