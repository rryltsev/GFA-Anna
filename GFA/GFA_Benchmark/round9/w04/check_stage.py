"""Read the w04 results and frozen inputs. Register files only once after local checks."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w04.geometry import D,A,register,entries,prev
from round9.w04.pt.audit import validate
from datetime import datetime,timezone
from decimal import Decimal as T,getcontext
import sys,re,hashlib,json
import pandas as pd,numpy as np
W=P('round9');Q=P('literature_request');manifest=D/'manifest.json'
rec='--record' in sys.argv
def rd(p,sep=','):
    return pd.read_csv(p,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def check_csv(p,z):
    if rec:z.to_csv(p,sep=';',encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(p,';'),z.astype(str).reset_index(drop=True))
def reserve():
    strict,_=data();assert len(strict)==120 and strict.system.nunique()==9
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762
    old=[rd(p,';')for p in (W/'Резерв_01.csv',W/'w02/Резерв_02.csv',W/'w03/Резерв_03.csv')]
    archive=rd(R/'Резерв.csv',';')
    seen={key(normalize(parse(s)))for s in archive['Состав, ат.%']}
    rows=[]
    for folder in ('pd','pt','gold'):
        for v in rd(D/folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in block|h|set(strict.system) and not any(set(p)<=a for a in sup)
            assert key(normalize(p))not in c|seen|set(strict.duplicate_group)
            src=v.url.split('/')[-1].split('.')[0].lower()
            assert src not in d|set(strict.originating_doi)
            assert (D/folder/v.asset).stat().st_size>1000 and v.earlier_proxy and v.locator
            assert v.kind in ('exact','bound') and float(v.Dmm.lstrip('<'))>0
            rows.append([s,v.formula,v.Dmm if v.kind=='exact'else '',v.Dmm.replace('.',',')if v.kind=='bound'else '','',v.protocol,v.url,v.locator,v.note,'',''])
    assert [r[:4]for r in rows]==[['Co-Pd-Si','Pd78Si16.5Co5.5','3',''],['P-Pd-Pt','Pt63.5Pd13.5P23','','<0,5']]
    z=pd.DataFrame(rows,columns=old[0].columns);check_csv(D/'Резерв_04.csv',z)
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(key(normalize(parse(s)))for s in u['Состав, ат.%']))==30
    assert u.iloc[:,2:5].ne('').sum().tolist()==[10,12,8] and u['Система'].nunique()==13
    table=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        table.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(table)==16
    check_csv(D/'Отбор_01–04.csv',pd.DataFrame(table,columns=rd(W/'Отбор_01.csv',';').columns))
    print('30 distinct compositions, 13 systems, 16 protocols, numeric/bound/size 10/12/8, eligible 0')
def secondary():
    gold=rd(D/'gold/catalog_checked.csv');flags=rd(D/'gold/R21_unflagged.csv')
    pall=rd(D/'pd/meltspin.csv')
    assert len(gold)==gold.formula.nunique()==44 and (gold.ACS_role=='RMG').all()
    assert len(pall)==97 and pall.formula.nunique()==50 and pall.landolt_AM_meltspin_indices_0based.ne('').all()
    assert len(flags)==11 and (flags.ACS_role=='RMG').all()
    assert len(set(flags.formula)&set(gold.formula))==1
    leads=rd(W/'catalog/leads.csv')
    a=leads[leads.possible_proxy=='False']
    remove=(a.source=='R21') & a.row.isin(flags.R21_row)
    assert (len(a),a.formula.nunique(),a.system.nunique(),remove.sum())==(90,38,22,11)
    b=a[~remove]
    assert (len(b),b.formula.nunique(),b.system.nunique())==(79,27,16)
    check_csv(D/'Метки_после_проверки.csv',b)
    print('R21 left among previously unflagged labels',len(b),b.formula.nunique(),b.system.nunique())
def geometry():
    register()
    models=js(prev/'structural/models.json')['core']
    rows=pd.read_csv(A/'scenario_points.csv')
    changes=rd(A/'scenarios.csv')
    assert changes.scenario.nunique()==8 and len(pd.read_csv(A/'comparison.csv'))==11
    for s in ('Ag-Mg-Yb','Mg-Pd-Yb'):
        for scenario,u in entries(models[s],s,changes):
            if scenario in ('R7','R8','elements'):continue
            a=rows[rows.scenario==scenario].set_index('formula')
            assert set(a.index)==set(u.index)
            np.testing.assert_allclose(a.loc[u.index,['x1','x2','x3']].values,u.values,rtol=0,atol=1e-10)
    g=pd.read_csv(D/'mg_summary.csv');limits=rd(D/'mg_limits.csv')
    assert len(g)==14 and g.pairs.sum()==288 and max(g.error)<6e-14 and max(g.spread)<1e-8 and max(g.balance)<1e-8
    centers=pd.read_csv(D/'mg_centres.csv')
    assert len(centers)==28 and np.all(centers.loss>=centers.lower-1e-9)and np.all(centers.upper>=centers.loss-1e-9)
    hh=centers[['h1','h2','h3']].values;zz=centers[['direct1','direct2','direct3']].values
    assert np.max(abs(.85*zz+.15*centers[['p1','p2','p3']].values-hh))<1e-8
    assert abs(g[g.scenario=='Ag_joint'].shift_vs_R8.iloc[0]+.8833333333333333)<1e-9
    observations=rd(R/'observations.csv')
    t=pd.read_csv(D/'mg_test.csv').dropna()
    assert set(t.system)=={'Ag-Mg-Yb','Ca-Mg-Pd','Mg-Pd-Yb'} and t.pairs.sum()==73 and t.n.sum()==29
    pair=rd(D/'mg_pairs.csv');assert len(pair)==73 and (pair.shortcut==pair.H).all()and(pair.H==pair.H15).all()
    getcontext().prec=40;zero=T(0);one=T(1);f=T('.15')
    # Check sufficient threshold by bisection, using only the observed compositions and input models.
    for row in t.itertuples():
        s=row.system;m=models[s];d=observations[observations.system==s];els=s.split('-')
        x=[[T(v)for v in d['x'+str(i+1)]]for i in range(3)]
        r=list(map(T,map(str,m['radii'])));r=[v*3/sum(r)for v in r]
        k=[r[i]+1/sum(1/r[j]for j in range(3)if i!=j)for i in range(3)]
        def sep(frac):
            interior=[];margin=[]
            for a in m['centres']['H']:
                h=list(map(T,map(str,a)));U=sum(ri*hi*(1-hi)for ri,hi in zip(r,h))
                vals=[max(zero,(h[i]-frac)/(1-frac),h[i]-frac*(U/(k[i]*(1-frac))).sqrt())for i in range(3)]
                interior.append(min(vals))
                margin.extend(vals[i]-max(x[i])for i,e in enumerate(els)if e!='Mg')
            return min(margin),interior[0]
        l=zero;u=T('.5')
        for _ in range(85):
            a=(l+u)/2
            if sep(a)[0]>0:l=a
            else:u=a
        assert abs(float(u)-row.f_open)<1e-12 and sep(u)[1]>0
        assert abs(float(sep(f)[0])*100-row.margin_atpct)<1e-10
        y=list(map(T,d.low));mg=x[els.index('Mg')]
        w=[(mg[j]<mg[i])+.5*(mg[j]==mg[i]) for i in range(len(y))for j in range(len(y))if y[j]>y[i]]
        assert len(w)==row.pairs and abs(sum(w)/len(w)-row.C)<1e-12
        print(s,'C',row.C,'open limit',round(float(u),7),'first interior lower bound',round(float(sep(u)[1]),8))
def checks():
    if rec:assert not manifest.exists()
    reserve();secondary();geometry();validate()
    q=rd(Q/'Очередь_09.csv',';')
    x=q[q['№']=='68'].iloc[0];meta=js(D/'pt/kraft.json')['message']
    assert x.DOI==meta['DOI']and meta['title'][0]in x['Статья']and len(q)>=45 and q.DOI.str.lower().is_unique
    for p in D.rglob('*.md'):
        for ln in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
            if ln.startswith(('https:','http:')):continue
            x=p.parent/ln.strip('<>').split('#')[0]
            if x==manifest and rec:continue
            assert x.is_file() and x.stat().st_size,(p,ln)
    if rec:
        assert len(q)==45 and (q['Приоритет']=='Первая очередь').sum()==8
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w04.csv',P('expansion/noble/US10161018.pdf'),P('expansion/noble/notes.md'),R/'precious/PtAgP.tsv',R/'Резерв.csv',W/'catalog/leads.csv']
        paths+=list(map(P,rd(D/'pt/pages.csv').path))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=1,bounds=1,sample=0),new_full=0,structural_scenarios=8,tests=14,fixed_order_systems=3,doi_added=[68],doi_count=45,sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w04 OK, SHA-256 files',len(hashes))
if __name__=='__main__':checks()
