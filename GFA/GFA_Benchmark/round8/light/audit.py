"""Offline search index and rod evidence audit. No fitted values."""
import pathlib,hashlib,sys,os
D=pathlib.Path(__file__).resolve().parent
B=D.parents[1]
os.chdir(B)
sys.path[:0]=[str(B/'local_lib'),str(B)]
import json, itertools
from expansion.cohort import historic
hsys,hdoi,hcomp,hsup=historic()
reg=json.loads(pathlib.Path("registration.json").read_text(encoding='utf8'))
a=json.loads(pathlib.Path("round7/design.json").read_text(encoding='utf8'))
b=set(a['excluded']+a['primary']+reg['excluded']+reg['landolt_previously_screened'])
b.update(json.loads(pathlib.Path("round6/light/blocked.json").read_text(encoding='utf-8')))
sub={'-'.join(sorted(k))for h in hsup for k in itertools.combinations(h,3)}
bad=b|sub
def ok(s):return '-'.join(sorted(s.split('-')))not in bad
RE="Y Sc La Ce Pr Nd Sm Gd Tb Dy Ho Er Tm Yb Lu".split()

import csv,re,html
data={}
for p in sorted(D.glob("o[abc]*.json")):
 for x in json.loads(p.read_text(encoding='utf8'))['results']:
  title=html.unescape(re.sub(r'<[^>]+>','',x['title'] or ''))
  if not title:continue
  doi=(x['doi']or'').replace('https://doi.org/','').lower()
  data[title]=dict(title=title,doi=doi,loc=p.name,oa=x['id'])
for x in csv.DictReader(open('round6/light/openalex.csv',encoding='utf-8-sig')):
 data.setdefault(x['title'],dict(title=x['title'],doi=x['doi'].split('doi.org/')[-1].lower(),loc='round6/light/openalex.csv',oa=''))
syms=set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po".split())
for i,(t,x)in enumerate(data.items()):
 es={m.group()for m in re.finditer(r'(?<![a-z])[A-Z][a-z]?(?![a-z])',t) if m.group()in syms}
 sy='-'.join(sorted(es))
 x.update(idx=i,system=sy,n=len(es),bad='blocked' if sy in bad else 'RF_DOI'if x['doi']in hdoi else 'PtPd' if es&{'Pt','Pd'}else 'candidate')

def save(file,r):
 with (D/file).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(r[0]),lineterminator='\n');w.writeheader();w.writerows(r)
save('excluded.csv',[dict(system=s,prior=int(s in b),RF_exact_or_subset=int(s in sub))for s in sorted(bad)])
save('index.csv',list(data.values()))
queries=[]
for p in sorted(D.glob("*.jsonl")):
 if p.name=='download.jsonl':continue
 for l in p.read_text(encoding='utf8').split('\n'):
  if l.strip():
   x=json.loads(l)
   queries.append(dict(group=p.stem,query=x['q'],results=json.dumps(x['results'],ensure_ascii=False)))
save("queries.csv",queries)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
downloads=[json.loads(l)for l in(D/'download.jsonl').read_text(encoding='utf8').split('\n')if l.strip()]
sources=[]
for x in downloads:
 if x['status']!='ok':continue
 p=D/pathlib.Path(x['path']).name
 assert digest(p)==x['sha256']
 sources.append(dict(file=p.name,sha256=x['sha256'],url=x['url'],retrieved=x['date']))
save("sources.csv",sources)
decs={
'CN100366781C':'Er–Y–Al–Co, ≥4 элемента',
'CN102002648B':'Один Sr60Mg18Zn22, получен стержень 3 мм. Другие составы с Li и Yb многокомпонентны.',
'CN102115854A':'Критический размер определяли на клине.',
'CN102534434A':'Ce–Ga–Cu уже в round7, иные составы с замещениями.',
'CN103305778A':'Один массовый состав Cu50Zr48Y2, размеры 3–10 мм, запрет RF.',
'CN104046929B':'Ce–Ga–Cu уже в round7.',
'CN109609880B':'Составы La–Ce–Al–C с четырьмя и более элементами.',
'CN1294290C':'Dy–Y–Al–Co, ≥4 элемента.',
'CN1632149A':'Составы с Y многокомпонентны, Sc–Al–Co исключён.',
'CN1664155A':'В примерах нет ряда из 5 тройных с критическими диаметрами.',
'CN1676657A':'Многокомпонентное легирование, включая Gd60Cu20Al10Ni10.',
'CN1710131A':'Примеры с Y и Sc многокомпонентны.',
'CN1844433A':'Многокомпонентное легирование Mg–Cu–Y, без ряда 5 новых прямых Dc.',
'WO2004111283A1':'Пример 2. Ca–Al–X с Cu, Ag, Mg, Zn запрещены по истории. По примеру 3 при снижении Al минимум четыре компонента.',
'CN1869274A':'Примеры 1–5, табл. 1. Одна форма 3 мм, нет индивидуальных пределов Dc.',
'CN100398687C':'Составы Sm–M–Al–Co с замещением другим РЗМ, четыре компонента.'}
assert all((D/(s+'.html')).is_file()for s in decs)
save("patent_audit.csv",[dict(id=s,url='https://patents.google.com/patent/'+s+'/en',reason=n)for s,n in decs.items()])
points=[]
def add(s,formula,v,src,sourceid,loc,method,kind):
 assert ok(s) and sourceid.lower()not in hdoi
 assert s=='-'.join(sorted(re.findall('[A-Z][a-z]?',formula)))
 assert abs(sum(map(float,re.findall(r'\d+\.?\d*',formula)))-100)<1e-6
 points.append(dict(system=s,formula=formula,Dmm=v,kind=kind,protocol=method,source=sourceid,url=src,locator=loc,admitted=False))
gdoi=json.loads((D/'gdfeal.json').read_text(encoding='utf8'))['message']['DOI']
for i,(f,v) in enumerate([('Gd65Fe20Al15','2'),('Gd65Fe15Al20','1'),('Gd70Fe15Al15','1')]):
 add('Al-Fe-Gd',f,v,'https://www.sciencedirect.com/science/article/abs/pii/S0925838806014721',gdoi,'Results, Fig. 1'+('abc'[i])+', Conclusions (XRD maxima)','copper-mould cylinders, XRD','author_maximum')
for i,f in enumerate(('Sm50Al25Co25','Sm58Al21Co21','Sm54Al19.8Co26.2','Sm54Al27.6Co18.4','Sm52Al26.2Co21.8'),1):
 add('Al-Co-Sm',f,'>=3','https://patents.google.com/patent/CN1869274A/en','CN1869274A','Example '+str(i)+(', Table 1 composition differs' if i==4 else ''),'copper-mould suction casting, XRD','common_test_diameter')
add('Al-Co-Sm','Sm55Al25Co20','>=4','https://www.sciencedirect.com/science/article/abs/pii/S0925838806006086','10.1016/j.jallcom.2006.05.072','Abstract, Fig. 1','cast rods, XRD','author_lower_bound')
add('Mg-Sr-Zn','Sr60Mg18Zn22','>=3','https://patents.google.com/patent/CN102002648B/en','CN102002648B','Example 1','copper mould, XRD','tested_size')
save('not_admitted.csv',points)
print('prior,training_combo,excluded',len(b),len(sub),len(bad),'unique_titles',len(data),'web',len(queries),'sources',len(sources),'direct',sum(y['kind']=='author_maximum'for y in points),'eligible',0)

