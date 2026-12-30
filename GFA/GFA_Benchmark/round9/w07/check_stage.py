"""Offline cross-check and single recording of the seventh wave."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w07 import plane,line,magnesium,subsets
from round9.w07.eutectic import index,scan,review
import json
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys
W=P('round9');D=W/'w07';A=D/'phase';L=D/'light';T=D/'rare';I=D/'ir';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv
def rd(path,sep=','):
    return pd.read_csv(path,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def table(name,rows,prototype):
    z=pd.DataFrame(rows,columns=rd(prototype,';').columns)
    if record:z.to_csv(D/name,sep=';',encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(D/name,';'),z.astype(str))
    return z
def reserve():
    strict,_=data();assert len(strict)==120 and strict.system.nunique()==9
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762
    old=[rd(p,';')for p in (W/'Резерв_01.csv',W/'w02/Резерв_02.csv',W/'w03/Резерв_03.csv',W/'w04/Резерв_04.csv',W/'w05/Резерв_05.csv',W/'w06/Резерв_06.csv')]
    archive=rd(R/'Резерв.csv',';')
    seen={key(normalize(parse(s)))for s in archive['Состав, ат.%']}
    rows=[]
    for folder in (T,I):
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in block|h|set(strict.system) and not any(set(p)<=a for a in sup)
            assert key(normalize(p))not in c|seen|set(strict.duplicate_group)
            origin={'Co68Ho2B30':('cn110938785b','1.5','exact','https://patents.google.com/patent/CN110938785A/zh'),
                    'Sm52Al24Co24':('10.1088/1674-1056/19/1/017102','3','sample','https://doi.org/10.1016/j.jmmm.2010.04.040'),
                    'Sm54Al23Co23':('10.1088/1674-1056/19/1/017102','3','sample','https://doi.org/10.1016/j.jmmm.2010.04.040'),
                    'Pr60Co30Al10':('10.1016/j.scriptamat.2005.11.023','3','sample','https://doi.org/10.1016/j.scriptamat.2005.11.023'),
                    'Ir10Ni55Ta35':('10.1038/s41563-021-01129-6','>4','bound','https://doi.org/10.1038/s41563-021-01129-6'),
                    'Ir10Ni50Ta40':('10.1038/s41563-021-01129-6','>4','bound','https://doi.org/10.1038/s41563-021-01129-6')}
            src,size,cat,link=origin[v.formula]
            assert src in v.locator.lower()and src not in {x.lower()for x in d|set(strict.originating_doi)}
            assert (folder/v.asset).stat().st_size>1000 and v.locator and v.protocol
            assert v.Dmm==size and cat==v.kind
            rows.append([s,v.formula,*[size if cat==k else '' for k in ['exact','bound','sample']],v.protocol,v.url,v.locator,v.note,v.earlier_proxy,link])
    assert len(rows)==6 and not len(rd(L/'reserve.csv'))
    z=table('Резерв_07.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(key(normalize(parse(s)))for s in u['Состав, ат.%']))==44
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,14,17] and u['Система'].nunique()==21
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    vs=rd(L/'extra.csv')
    assert len(vs)==3 and set(vs.system)=={'Mg-Yb-Zn'}<=set(strict.system)
    assert vs.Dmm.tolist()==['1','>=1','>=1']
    assert vs.kind.tolist()==['exact','bound','bound'] and vs.protocol.nunique()==2
    for v in vs.itertuples():
        p=parse(v.formula)
        assert '-'.join(sorted(p))==v.system and abs(sum(p.values())-100)<1e-8
        assert key(normalize(p))not in set(strict.duplicate_group)|seen|c
        assert all((L/n).stat().st_size>1000 for n in v.asset.split('|'))
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==26
    table('Отбор_01–07.csv',tests,W/'Отбор_01.csv')
    print('Reserve 44 distinct compositions, 21 systems, 26 protocols, numeric/bound/size 13/14/17, eligible 0. Existing Mg-Yb-Zn: 1 exact + 2 bounds separately')
def validate():
    for f,h in js(T/'locked.json').items():assert sha(T/f)==h,f
    for f,h in js(L/'inputs.json').items():assert sha(L/f)==h,f
    for a in rd(T/'family_sources.csv').itertuples():assert sha(a.source)==a.sha256
    for a in rd(L/'extra_sources.csv').itertuples():assert sha(L/a.local_path)==a.sha256
    for folder,n in [(T,100),(L,134)]:
        x=rd(folder/'sources.csv')
        assert (x.sha256!='').sum()==n
        for a in x.itertuples():
            if a.sha256:assert sha(folder/a.name)==a.sha256,a.name
    assert rd(T/'family_37443050.csv').matched_temperature_count.astype(int).sum()==12
    assert len(rd(T/'queries.csv'))==255
    assert rd(T/'index6.csv')['index'].tolist()==list(map(str,[1373,2471,5766,6160,8905,10158]))
    assert rd(T/'ho_table.csv').query("mask762=='False'").formula.tolist()==['Co68Ho2B30']
    a=rd(L/'jilani_checks.csv')
    assert len(a)==24 and a.Zc_um.str.startswith('<').sum()==3
    assert np.array_equal(a.reported_Dc_um.astype(int),np.rint(a.Zc_um.str.lstrip('<').astype(float)/.7))
    assert rd(L/'sr_similarity.csv').profile_r.astype(float).min()>.9925
    assert len(rd(L/'citing.csv'))==413 and len(rd(L/'patent_checks.csv'))==28
    logs=[json.loads(t)for t in (A/'download.jsonl').read_text(encoding='utf8').splitlines()]
    assert sum('sha256'in p for p in logs)==123
    for p in logs:
        if p.get('sha256'):assert sha(A/p['path'])==p['sha256'],p['path']
    assert len(rd(A/'locators.csv'))==24
    assert len(rd(A/'comparison.csv'))==7
    st=pd.read_csv(A/'sites.csv')
    eq=st.multiplicity*st.occ/st.Z
    np.testing.assert_allclose(eq,st.count_per_formula)
    values=st.groupby(['source','el']).count_per_formula.sum()
    for k,val in [('Ca',.94),('Mg',2.06),('Pd',1)]:assert abs(values['Johnscher_2013_Tab3',k]-val)<1.e-10
    for k in ['cod4344883.cif','ic6b01124_si_002.cif']:assert abs(values[k,'Pd']-5.219)<1.e-10
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    if record:
        assert not (q['№']=='28').any()and len(q)==50
        for v,p in [('73',T/'PrCross.json'),('74',A/'Y582_c.json')]:
            row=q[q['№']==v].iloc[0];m=js(p)['message']
            assert m['DOI'].lower()==row.DOI.lower()and m['title'][0]in row['Статья']
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==19
        for title,extract in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
            assert set((Q/(title+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(extract.DOI)
    for p in D.rglob('*.md'):
        for ln in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
            if ln.startswith(('https:','http:','#')):continue
            f=p.parent/unquote(ln.strip('<>').split('#')[0])
            if f==manifest and record:continue
            assert f.is_file()and f.stat().st_size,(p,ln)
    return q
def main():
    if record:assert not manifest.exists()
    reserve();q=validate()
    # Child checkers always run read-only, even when the parent is recording the wave.
    sys.argv=sys.argv[:1]
    review.main();index.main();scan.main()
    plane.main();line.main();magnesium.main();subsets.main()
    counts=pd.read_csv(D/'counts.csv')
    assert counts['count'].sum()==2**21 and counts.second.sum()==8320
    assert counts[counts.kept>=15].second.sum()==0 and len(pd.read_csv(D/'joint.csv'))==90
    t=pd.read_csv(D/'cases.csv')
    assert len(t)==405 and sum(t.type=='grid')==384 and np.allclose(t.C,16/29)
    assert (t.Hit2==0).all() and (t[['wins','ties','loss']].values==[12,8,9]).all()
    st=pd.read_csv(D/'centres.csv')
    assert len(st)==810 and st.max_error.max()<1e-12 and st.balance.max()<1e-15
    assert len(pd.read_csv(D/'proof.csv'))==36 and len(pd.read_csv(D/'polynomials.csv'))==96
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w07.csv',P('round3/transition/CN108977737A.pdf'),P('round3/transition/ir_unconfirmed.tsv'),R/'Резерв.csv',R/'observations.csv']
        paths+=list(map(P,rd(T/'family_sources.csv').source))
        paths+=[(L/p).resolve().relative_to(P.cwd())for p in list(js(L/'inputs.json'))+list(rd(L/'extra_sources.csv').local_path)]
        paths+=list(map(P,js(D/'plan.json')['sha256']))
        paths+=[W/'w06/geometry.py',W/'w06/variants.py']
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=1,bounds=2,sample=3),existing_series_extra=dict(exact=1,bounds=2),new_full=0,phase_alternatives=7,grid=384,single_omissions=21,extrema=36,subsets=2**21,binary_scan=1009,doi_added=[73,74],doi_recovered=[28],doi_count=50,sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w07 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()

