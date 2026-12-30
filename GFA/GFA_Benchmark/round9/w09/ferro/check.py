"""Offline audit and export from local primary publications, no model fitting."""
import os,sys,itertools,hashlib
from decimal import Decimal
from pathlib import Path as P
D=P(__file__).resolve().parent
os.chdir(D)
base=D.parents[2]
sys.path.insert(0,str(base/'local_lib'))
from survey import *
import pymupdf as fitz
from itertools import combinations
def sha(f):
    return hashlib.sha256(P(f).read_bytes()).hexdigest()
def formula_key(f):
    f=f.replace(' ','')
    pairs=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',f)
    if ''.join(a+b for a,b in pairs)!=f:return None
    return tuple(sorted((a,Decimal(b)) for a,b in pairs))
def validate(f):
    k=formula_key(f)
    assert k and len(set(a for a,v in k))==len(k)
    assert sum(v for a,v in k)==100,f
    return '-'.join(a for a,v in k)
us=base/'round3/light/US20050263216A1.pdf'
cn=base/'round3/light/ybCN.pdf'
assets=[]
for file,renders in [(us,[(14,1.04,'US_Method14.png'),(15,1.04,'US_Method15.png'),(16,1.7,'US_FeMB.png')]),(cn,[(23,1.87,'CN_Ex23.png'),(24,1.23,'CN_Ex24.png')])]:
    meta=load(str(file)+'.meta.json')
    assert sha(file)==meta['sha256']
    with fitz.open(file) as doc:
        for p,z,title in renders:
            rendered=doc[p-1].get_pixmap(matrix=fitz.Matrix(z,z))
            assert rendered.samples==fitz.Pixmap(title).samples
            assets.append([file.relative_to(base).as_posix(),meta['source']+'#page='+str(p),p,sha(file),title,sha(title)])
save('primary_files.csv','file,url,page,sha256,image,sha256_image',assets)
U=assets[2][1];C=assets[3][1]
prior0=set((base/'round8/mining/excluded.txt').read_text(encoding='utf-8-sig').split())
prior=set(load('../../w03/transition/blocked.json'))
assert len(prior0)==762 and len(prior)==772
assert prior=={r['system'] for r in rows(base/'round8/light/excluded.csv')}
assert prior==prior0|{r['Система'] for r in rows(base/'round8/Dmax_строго.csv',';')}|{'Ag-P-Pt'}
archives=[base/'round8/Резерв.csv',P('../../Резерв_01.csv')]+[P('../../w%02d/Резерв_%02d.csv'%(i,i)) for i in range(2,9)]
previous=[r for file in archives for r in rows(file,';')]
assert len(previous)==80
previous_ids={formula_key(r['Состав, ат.%']) for r in previous}
prior_files=[P('../../transition/reserve.csv'),P('../../light/reserve.csv')]+list(P('../..').glob('w0[2345678]/*/reserve.csv'))
previous_ids|={formula_key(r['formula']) for f in prior_files for r in rows(f) if r.get('formula')}
previous_systems=prior|{r['Система'] for r in previous}|{r['system'] for f in prior_files for r in rows(f) if r.get('system')}
proxies=defaultdict(list)
for file,idx in [('../../catalog/leads.csv','row'),(base/'data/bulk.csv','source_row')]:
    for r in rows(file):
        k=formula_key(r['formula'])
        if k:proxies[k].append(r['source']+' '+str(r[idx]))
# Manual double reading of Table 5, US patent printed p.7 and CN printed p.23.
elements='Sn Zr Hf Nb Ta Sc La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Yb'.split()
us_rows=dict(zip(elements[:-1], '- - - - - 2 - - - - - - - - >=1 >=1 >=1'.split(),strict=True))
cn_rows=dict(zip(elements, '- - - - - 2 - - - - - - - - >=1 >=1 >=1 >=1'.split(),strict=True))
negative='Sn Zr Hf Nb Ta La Ce Pr Nd Sm Eu Gd'.split()
assert all(us_rows[k]==v for k,v in cn_rows.items() if k!='Yb')
assert all(us_rows[k]=='-' for k in negative)
res=[];evidence=[]
for m in elements+['Th']:
    f=f'Fe72{m}6B22'
    k=formula_key(f)
    s=validate(f)
    old='|'.join(proxies[k])
    if m in negative:bound='<0.5'
    elif m=='Sc':bound='>=2'
    elif m in ('Yb','Dy','Ho','Er'):bound='>=1'
    else:bound=''
    branch='Tb/Th conflict' if not bound else 'excluded' if s in previous_systems else 'reserve'
    evidence.append((s,f,m,us_rows.get(m,''),cn_rows.get(m,''),int(m in negative),bound,int(s in prior0),int(s in prior),int(s in previous_systems),int(k in previous_ids),old,branch))
    if branch!='reserve':continue
    assert not old and k not in previous_ids and s not in prior
    locator='US20050263216A1, PDF с. 16 (печ. 7), пример 3 §§0109–0112, табл. 5, '+m+'. Метод §§0073–0076, 0081, 0093 (PDF с. 14–15). CN100477025C, с. 23–24, пример 3, табл. 5.'
    asset='US_FeMB.png';url=U
    note='Инжекционное литьё стержней в медную форму. XRD серии по §0110, индивидуальная дифрактограмма не приведена. '
    if m=='Sc':
        note+='Для Sc табл. 5 в обеих версиях даёт стеклообразный стержень 2 мм, верх испытанного диапазона §0110. Lin et al. 10.1063/1.1901808, с. 162501-2, нижняя граница. В §0093 общий критерий более 95 об.% аморфной фазы.'
    elif m=='Yb':
        url=C;asset='CN_Ex23.png'
        locator='CN100477025C, с. 23, пример 3, табл. 5, последняя строка Yb, далее с. 24 первый абзац. US20050263216A1, PDF с. 16 §0110.'
        note+='Yb ≥1 мм указан в китайской таблице и следующем абзаце. В §0110 США Yb в перечне опыта, в американской таблице отсутствует. В §0093 общий критерий более 95 об.% аморфной фазы.'
    else:
        note+='Для '+m+' §0111 явно указывает неудачу даже при 0,5 мм. В обеих табл. 5 прочерк. Порог взят из текста, его нельзя заменить нулём.'
    res.append((s,f,'bound',bound,url,locator,note,'Chin_Lin_Fe72M6B22_ex3_Cu_injection_XRD',asset,old))
assert {z[0] for z in res}=={'B-Ce-Fe','B-Fe-Sn','B-Fe-La','B-Fe-Pr','B-Fe-Sm','B-Eu-Fe','B-Fe-Sc','B-Fe-Yb'}
assert 'B-Fe-Tb' in prior0 and 'B-Fe-Th' not in prior
assert len(res)==8 and len(set(z[0] for z in res))==len(set(z[1] for z in res))==8
assert Counter(z[3] for z in res)=={'<0.5':6,'>=2':1,'>=1':1}
save('reserve.csv',P('../../w08/ni/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0],res)
save('table5.csv','system,formula,M,US_Table5_mm,CN_Table5_mm,US_p0111_failure_at_0_5,conservative_bound_mm,mask762,mask772,prior_system,prior_nominal,earlier_proxy,decision',evidence)
# Hu et al. table 1, checked from image, retain printed values even if difference is 1 K.
Dc=[1,1,1.5,2,2.5,3,1.5]
Tg=[824,849,864,871,880,886,908]
Tx=[863,897,919,943,964,975,976]
delta=[39,48,55,72,84,90,68]
t=[]
for i in range(7):
    f=f'Fe{71-i}'+(f'Ho{i}' if i else '')+'Nb6B23'
    s=validate(f)
    if not i: assert s in prior0
    t.append([i,f,s,len(s.split('-')),Dc[i],Tg[i],Tx[i],delta[i],Tx[i]-Tg[i],delta[i]-(Tx[i]-Tg[i]),'quaternary' if i else 'mask762','https://doi.org/10.1016/j.jallcom.2019.151675','FeHo.pdf p.5 Table 1, p.3 Fig.4, p.2 Sect.2'])
assert [r[9] for r in t]==[0,0,0,0,0,1,0]
save('hu_excluded.csv','x,formula,system,elements,Dc_mm,Tg_K,Tx_K,printed_delta_K,calc_delta_K,discrepancy_K,decision,url,locator',t)
for f in ['Fe70.4C7.1Si3.3B5.5P8.7Mo2.5Al2Ga0.5','Fe69.4C7.1Si3.3B5.5P8.7Mo2.5Al2Ga0.5S1','Co71Mo9P14B6']:
    assert len(validate(f).split('-'))>3
for f in ['Ni70W22B8','Ni70W20B10','Ni66W22B12','Ni60W35B5','Ni60W30B10']:
    assert validate(f)=='B-Ni-W'
route={z['publication'] for z in rows('../../w08/cross/next.csv') if z['route']=='Fe/Co'}
assert route=={'CN106676432A','CN106906432B','DE2861328D1','CN109457166B'}
assert load('Dual_refs.json')['message']['reference'][41]['DOI']=='10.1063/1.1901808'
graph()
from patents import review
review()
import sources
summary=dict(task_patents=len(route),mask762=len(prior0),mask772=len(prior),old_reserve_rows=len(previous),mask_with_old_reserves=len(previous_systems),reserve_compositions=len(res),earlier_proxy=sum(bool(v[-1]) for v in res),exact=0,eligible_series=0,bounds=Counter(z[3] for z in res),table5_rows_cn=len(cn_rows),table5_rows_us=len(us_rows),lin_forward=len(load('LinS2.json')['citations']),metadata=len(rows('index.csv')))
assert sha('EP0002923B1.pdf')==sha('RayEP.pdf')
assert len(rows('reserve.csv'))==8
queries=load('search.json')
assert len(set(z['key'] for z in queries))==len(queries)
summary.update(search_groups=len(queries),web_strings=sum(len(z['queries']) for z in queries),publications_in_screen=len(rows('screen.csv')),bulk_hits=sum(load(f)['total'] for f in P().glob('bulk*.json') if 'meta' not in f.name),indexed_previous=sum(int(r['indexed_doi']) for r in rows('index.csv')))
P('audit.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
print(summary)
