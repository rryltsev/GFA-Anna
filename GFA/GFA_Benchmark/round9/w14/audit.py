"""Independent arithmetic from printed formulae, registry and unfiltered historical data."""
import csv,re,itertools,collections,sys,json,math
from fractions import Fraction as F
from .plan import sha,js,P,D,W,A,B,R,plan,flags
def rows(p,sep=','):
 with P(p).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def save(p,h,o,rec,sep=','):
 p=D/p
 if isinstance(h,str):h=h.split()
 z=[list(map(str,v))for v in [h,*o]]
 assert all(len(v)==len(h)for v in z)
 if rec:
    assert not p.exists(),p
    with p.open('w',encoding='utf-8-sig',newline='')as f:csv.writer(f,delimiter=sep).writerows(z)
 with p.open(encoding='utf-8-sig',newline='')as f:assert list(csv.reader(f,delimiter=sep))==z,p
def parse(s):
 parts=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',s)
 assert ''.join(x+y for x,y in parts)==s and len(dict(parts))==len(parts),s
 return {x:F(y)for x,y in sorted(parts)}
def triple(c):
 assert len(c)==3 and all(t>0 for t in c.values())
 return '-'.join(sorted(c))
def key(c):return tuple((x,v/sum(c.values()))for x,v in sorted(c.items()))
def inputs():
 registry=js('registration.json')
 tr=[r for r in rows('data/bulk.csv')if r['source']=='D06']
 assert len(tr)==998
 bad={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
 drop={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348','10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
 train=[t for t in tr if t['reference'].lower()not in drop and t['system_bulk']not in bad]
 assert len(train)==845
 mask=collections.defaultdict(list)
 assert len(set(registry['excluded']))==24 and len(set(registry['landolt_previously_screened']))==107
 for k in ('excluded','landolt_previously_screened'):
    for s in registry[k]:mask[s].append(k)
 for r in rows('expansion/coverage.csv'):
    if r['kind']in ('thresholds','support'):mask[r['system']].append('expansion/'+r['kind'])
 for s in ('Cu-Ga-La','B-Co-Ta','Al-Fe-Nd','B-Fe-Y'):mask[s].append('explicit')
 ref=set();comp=set();tri=set();sup=collections.defaultdict(list)
 for t in train:
    z=json.loads(t['composition'],parse_float=F,parse_int=F);s='-'.join(sorted(z))
    assert s==t['system_bulk'] and min(z.values())>0
    comp.add(key(z))
    ref.update(k.lower()for k in [t['reference'],t['originating_doi']]if k)
    if len(z)==3:tri.add(s);mask[s].append('D06 '+t['source_row'])
    if len(z)>3:
        for sub in itertools.combinations(sorted(z),3):
            sup['-'.join(sub)].append('D06 '+t['source_row']+' '+s)
 assert len(tri)==48 and sorted(mask)==sorted(js(A/'design.json')['excluded'])
 for s,v in sup.items():mask[s].extend(v)
 assert len(mask)==762 and sorted(mask)==(R/'mining/excluded.txt').read_text().splitlines()
 return mask,ref,comp
def compare(rec=False):
 plan()
 mask,ref,comp=inputs()
 save('mask.csv','system n reasons',[[s,len(v),' | '.join(v)]for s,v in sorted(mask.items())],rec)
 pre=rows(A/'observations.csv')
 controls=collections.defaultdict(list)
 for t in pre:
    assert t['geometry']=='rod'and t['target']=='Dmax_mm'
    c=parse(t['formula']);s=triple(c)
    assert s==t['system']and key(c)not in comp and t['originating_doi'].lower()not in ref
    assert F(t['sum_raw'])==sum(c.values()) or math.isclose(float(t['sum_raw']),float(sum(c.values())),abs_tol=1e-10)
    assert all(abs(F(t['x'+str(j)])-f)<F('1e-13')for j,(a,f)in enumerate(key(c),1))
    controls[s].append(t)
 assert len(pre)==205
 decisions=[];keep={}
 for s,g in sorted(controls.items()):
    assert len({v['series_id']for v in g})==len({v['originating_doi']for v in g})==1
    assert len({key(parse(v['formula'])) for v in g})==len(g)
    x=[v for v in g if v['low']==v['high'] and math.isfinite(float(v['low']))and F(v['low'])>0 and v['open_low']==v['open_high']=='0']
    pairs=sum(F(u['low'])!=F(v['low']) for u,v in itertools.combinations(x,2))
    reasons=[k for cond,k in [(s in mask,'D06'),(len(x)<5,'n<5'),(pairs<3,'pairs<3')]if cond]
    if not reasons:keep.update({v['obs_id']:v for v in x})
    decisions.append([s,len(g),len(x),len(g)-len(x),pairs,' '.join(reasons)or 'pass',g[0]['originating_doi'],' | '.join(mask.get(s,[]))])
 save('attrition.csv','system total numeric limits pairs status source exclusions',decisions,rec)
 assert sum(z[2] for z in decisions)==161 and len(keep)==120 and sum(z[4] for z in decisions if z[5]=='pass')==641
 r8={v['obs_id']:v for v in rows(R/'observations.csv')}
 out={v['obs_id']:v for v in rows(R/'Dmax_строго.csv',';')}
 assert set(keep)==set(out)==set(r8)
 evidence={}
 for work in ('phases','light','patent','rare'):
    for v in rows(D/work/'readings.csv'):
        a=parse(v['formula']);assert triple(a)==v['system']
        assert (D/work/v['asset']).is_file()and v['locator']and v['source']
        k=key(a);assert k not in evidence
        evidence[k]=(work,v)
 assert len(evidence)==121
 extra='Mg73.75Pd16.25Yb10'
 _,control=evidence.pop(key(parse(extra)))
 old,=[t for t in pre if t['formula']==extra]
 assert F(control['Dmm'])==F(old['low'])==4 and old['high']=='inf'
 hh={u['system']:u for u in rows(D/'phases/coverage.csv')}
 assert set(hh)=={t['system']for t in keep.values()} and [s for s,h in hh.items()if h['admitted_h15']=='1']==['B-Co-W']
 score={(t['system'],t['method']):t for t in rows(B/'series.csv')}
 for s,_,n,_,npairs,verdict,src,_ in decisions:
    if verdict!='pass':continue
    for m in ('W','H','RF'):
        z=score[s,m]
        assert (int(z['n']),int(z['pairs']),z['source'].lower())==(n,npairs,src.lower())
    assert int(hh[s]['n'])==n and int(hh[s]['pairs'])==npairs
 data=[]
 for oid,t in sorted(keep.items(),key=lambda v:(v[1]['system'],v[1]['formula'])):
    c=parse(t['formula']);k=key(c);s=triple(c)
    work,v=evidence.pop(k)
    assert v['formula']==t['formula']==out[oid]['Состав, ат.%']and s==out[oid]['Система']
    val=F(v['Dmm']);assert val==F(t['low'])==F(t['Dmm'])==F(out[oid]['Численный Dmax, мм'].replace(',','.'))
    for col in ['system','formula','series_id','originating_doi','method','low','high','geometry','x1','x2','x3']:
        assert t[col]==r8[oid][col],(oid,col)
    marks=[tag for tag,ff in flags.items()if v['formula']in ff]
    if s=='Al-Co-Ho' and c['Ho']<55:marks.append('ho_all')
    if s=='Mg-Yb-Zn':marks.append('patent')
    data.append([oid,s,v['formula'],str(float(sum(c.values()))).replace('.',','),*(str(f)for _,f in k),str(float(val)).replace('.',','),t['originating_doi'],t['method'],t['series_id'],v['locator'],work+'/'+v['asset'],v['source'],v['comment'],', '.join(marks),hh[s]['admitted_h15']])
 assert not evidence
 save('Сверка_120.csv',['obs_id','Система','Состав, ат.%','Сумма, ат.%','x1 (точно)','x2 (точно)','x3 (точно)','Dmax, мм','Источник','Метод','Серия','Локатор','Файл','Ссылка','Примечание','Сценарии удаления','Полное H15'],data,rec,';')
 print('Exact transcriptions',len(data),'preserved bound',extra,'independent exclusions',len(mask),'sources',len({x[8] for x in data}))
if __name__=='__main__':compare('--record'in sys.argv)
