from pathlib import Path
import os, hashlib, json, sys, platform, importlib.metadata as im
from urllib.request import urlopen
from zipfile import ZipFile
from itertools import combinations
import pandas as pd
import re, gzip
os.chdir(Path(__file__).resolve().parent)
SYS={'AlNi':['Al','Co','Ni'],'AlMn':['Al','Co','Mn'],'Zr':['Zr','Ni','Al'],
     'P':['Ni','Nb','P'],'Ag':['Ag','Co','Cr'],'Fe':['Fe','Ti','Nb'],'Co':['Co','Ti','Zr']}
def write(p,d):Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False,sort_keys=True)+'\n',encoding='utf-8',newline='\n')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def csv(p,d):pd.DataFrame(d).to_csv(p,index=False,float_format='%.15g',encoding='utf-8-sig',lineterminator='\n')
src={
'hipt.json.gz':('https://ndownloader.figshare.com/files/13298018','4a4c60ef227891203570dbc3decb606649b877f6b75289afd4e78fe8e8095e63'),
'landolt.json.gz':('https://ndownloader.figshare.com/files/13314428','748efd0bd85da497ebcb894b2681bc7c16aed52295344432ca501216832aa260'),
'mdf.parquet':('https://huggingface.co/datasets/foundry-ml/dataset_metallicglass_dmax/resolve/dfdbdbf1b873b56e4768120357e46b86146c8aa5/data/train-00000-of-00001.parquet','cd9a1341dfe5720259852ed44bbbc9bc7c4883eaef270a9ab76550ae2f0e597e'),
'gab.zip':('https://pmc-oa-opendata.s3.amazonaws.com/PMC7516748.1/entropy-22-00292-s001.zip','56e6cf2429b35b35a8bfa804611f3b69189a03bd4cfee8f36b291d460663b18f'),
'tak.tsv':('https://raw.githubusercontent.com/hackingmaterials/matminer/main/src/matminer/utils/data_files/MiedemaLiquidDeltaHf.tsv','5b461ab99d7605fb8b306bda9cfe047b266ffa3e67387cb4b0ffeccaf57a5f48')}
def get(f):
 p=Path('cache')/f
 if not p.exists() and (Path('../sources')/f).exists():p=Path('../sources')/f
 if not p.exists():
  p.parent.mkdir(exist_ok=True)
  with urlopen(src[f][0],timeout=120) as r:b=r.read()
  assert hashlib.sha256(b).hexdigest()==src[f][1]
  p.write_bytes(b)
 assert sha(p)==src[f][1]
 return p
def constants():
 z=ZipFile(get('gab.zip'))
 def tab(f):return {a:float(b) for a,b in (l.split() for l in z.read('database/'+f+'.txt').decode().splitlines() if l.strip())}
 h=tab('mixing_enthalpies_AB')
 ht={'-'.join(sorted((a,b))):float(v) for a,b,v in (l.split() for l in get('tak.tsv').read_text().splitlines()[1:] if l.strip())}
 el=sorted(set().union(*SYS.values()))
 pairs=sorted({'-'.join(sorted(k)) for e in SYS.values() for k in combinations(e,2)})
 keys=dict(r_A='atomicRadii',mass_g_mol='atomic_weights',Tm_K='meltingTemperatures',rho_kg_m3='densities')
 write('data/constants.json',dict(elements={e:{k:tab(f)[e] for k,f in keys.items()} for e in el},
     h_Gabski={a:h[a] for a in pairs},h_Takeuchi={a:ht[a] for a in pairs}))
def lb():
 raw=json.load(gzip.open(get('landolt.json.gz')))
 assert raw['columns']==['formula','phase','processing','gfa'] and len(raw['data'])==7191
 rows=[]
 for idx,(f,p,m,y) in zip(raw['index'],raw['data']):
  if m!='meltspin':continue
  q=re.findall(r'([A-Z][a-z]?)([\d.]+)',f)
  if len(q)!=3 or ''.join(a+b for a,b in q)!=f:continue
  c={a:float(b) for a,b in q}
  if len(c)!=3 or min(c.values())<=0 or abs(sum(c.values())-100)>1e-6:continue
  assert y==int(p=='AM')
  row={'id':idx,'formula':f,'phase':p,'y':y,'chem':'-'.join(sorted(c))}
  rows.append((row,c))
 return rows
def split():
 d={}
 for row,c in lb():
  for s in ['AlNi','AlMn','Zr']:
   if set(c)!=set(SYS[s]):continue
   a,b,e=[c[i] for i in SYS[s]]
   ids,ph=d.setdefault((s,a,b,e),([],set()))
   ids.append(str(row['id']));ph.add(row['phase'])
 trials=[];obs=[]
 def add(s,i,abc,phase,y,alt,ref):
  key=f'{s}_{i:03d}';trials.append(dict(series=s,id=key,a=abc[0],b=abc[1],c=abc[2]))
  obs.append(dict(id=key,phase=phase,y=y,alternative=alt,src=ref))
 for (s,a,b,e),(ids,ph) in sorted(d.items()):
  marked='|'.join(sorted(ph))
  y=int('AM' in ph) if len(ph)==1 else ''
  add(s,len(trials),(a,b,e),marked,y,int('AM' in ph),'LB id '+','.join(ids))
 for i,(a,b,e,y) in enumerate([(58.8,40.2,1,3),(59,39.5,1.5,3),(59.2,38.8,2,5),(59.3,38.2,2.5,4),(59.5,37.5,3,2),(59.7,36.8,3.5,2)]):
  add('P',i,(a,b,e),'diameter_mm',y,4 if e==1.5 else y,'Ruschel Table 1 / Fig 1a')
 for i,(a,b) in enumerate([(58.8,39.2),(59.2,38.8),(59.6,38.4)]):
  add('Pcut',i,(a,b,2.),'AM_5mm' if i==1 else 'partial_5mm',int(i==1),int(i==1),'Ruschel Fig 1d, Ni-P self produced')
 for k,vals in enumerate([[3,4,4,4,3,2],[None,2,4,4,3,2],[3,4,4,4,4,3]]):
  for j,y in enumerate(vals,1):
   if y is None:continue
   p=j/2; ni=[62-.62*p,62,62-p][k]
   add('P',10*(k+1)+j,(ni,100-p-ni,p),'diameter_mm',y,y,'Ruschel PhD Tab 4.1 group '+str(k+1))
 raw=json.load(gzip.open(get('hipt.json.gz')))
 for idx,(f,system,met,phase,y) in zip(raw['index'],raw['data']):
  if system not in ('FeTiNb','CoTiZr'):continue
  assert met=='sputtering' and y==int(phase=='AM')
  s=system[:2]
  q={a:float(b) for a,b in re.findall(r'([A-Z][a-z]?)([\d.]+)',f)}
  assert set(q)==set(SYS[s]) and abs(sum(q.values())-100)<.002
  add(s,idx,[q[a]*100/sum(q.values()) for a in SYS[s]],phase,y,y,'HiTp id '+str(idx))
 csv('data/trials.csv',trials);csv('data/obs.csv',obs)
 assert pd.DataFrame(trials).groupby('series').size().to_dict()==dict(AlNi=43,AlMn=18,Zr=178,P=23,Pcut=3,Fe=1306,Co=1281)
if __name__=='__main__':
 if '--sources' in sys.argv or not Path('data/constants.json').exists():constants()
 get('mdf.parquet')
 split()
 write('protocol.json',dict(systems=SYS,sources=src,inputs={str(i):sha(i) for i in sorted(Path('data').glob('*')) if i.is_file()},
  software={k:im.version(k) for k in ['numpy','pandas','scipy','scikit-learn','pyarrow','matplotlib']},
  sources_known=True,selection='Retrospective. Before any predictions a better source (PhD Tab 4.1) enlarged P 6 to 23 rods, Pcut section secondary. Fe/Co HiTp pair added for exact negative and positive film tests. Al-rich pair and Zr broad ribbon comparator. Ag only qualitative. No claims of independence between control points.',
  scores='Minimum H0, P_HS, P_HSS, Rc, Theta(H0) ranks 1 and 2 using original bench/root_search. Two starts grids 10/20, two valid roots per family required on both. No fallback. Grid positive 1 and 0.5 at.%, Gabski and Takeuchi inputs. Lexicographic grid ties, also store all optimum nodes. Medoid mean over tied centers. Raw centers to order observations; alternative all-by-distance.',
  classifier='RF classifier 500 trees, sqrt, bootstrap False, seed 0, default threshold >=0.50 with 0.4 and 0.6 sensitivity. Train only meltspin, valid positive ternaries, no conflicting labels, all study systems held out. Binary AM vs other. isBMG from Gabski applied as separate reference rule (bulk domain).',
  diameter='RF regressor as initial project with original exclusions plus all study triples (and supersets in strict), Ruschel DOI excluded. P=1.5 uses Table 1 with Fig 1a sensitivity. Plate and binary excluded.',
  coverage='AM vs AC/CR on ribbons. Primary remove conflicts; alternative AM if any. Also remove unconfirmed Al87Co2Ni11; common support exact and bounds; partial phase as secondary endpoint without retraining. Categorical metrics only at tested points. Matched Al pair need not cover the same sites.',
  evaluation='Grid d=L1/2 to observed AM or Dmax optimum. Tied ranks averaged uniformly. Hit probability for k=1,3 without replacement; first positive rank bounds and expectation; AUC/AP binary when both classes exist. Random uniform and medoid. No d or recall when no positives. Distances also to nearest measured site. Ag qualitative comparison only.'))
 print('Protocol and trials recorded')

