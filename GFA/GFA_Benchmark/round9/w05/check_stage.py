"""Offline cross-check and single recording of the fifth wave."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w05 import ho_replay,c15,region
from round9.w05.catalog import screen,trace,visual
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys
W=P('round9');D=W/'w05';A=D/'phase';L=D/'light';T=D/'transition';Q=P('literature_request')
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
    old=[rd(p,';')for p in (W/'Резерв_01.csv',W/'w02/Резерв_02.csv',W/'w03/Резерв_03.csv',W/'w04/Резерв_04.csv')]
    archive=rd(R/'Резерв.csv',';')
    seen={key(normalize(parse(s)))for s in archive['Состав, ат.%']}
    rows=[]
    for folder in (T,L,D/'catalog'):
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in block|h|set(strict.system) and not any(set(p)<=a for a in sup)
            assert key(normalize(p))not in c|seen|set(strict.duplicate_group)
            source='10.1063/1.2908047'if folder==L else '10.1016/j.jnoncrysol.2011.01.020'
            assert source in v.locator and source not in d|set(strict.originating_doi)
            assert (folder/v.asset).stat().st_size>1000 and v.earlier_proxy and v.locator
            assert v.kind in ('sample','exact')and v.Dmm==('3'if folder==L else '2')
            link='https://doi.org/10.1016/j.jnoncrysol.2008.07.012' if folder==L else 'https://doi.org/'+source
            rows.append([s,v.formula,v.Dmm if v.kind=='exact'else '','',v.Dmm if v.kind=='sample'else '',v.protocol,v.url,v.locator,v.note,v.earlier_proxy,link])
    assert [r[1]for r in rows]==['Tm55Al25Co20','Ta42Ni42Co16','Ta42Ni40Co18','Ta42Ni38Co20']
    assert rows[2][2]=='2'and 'около' in rows[2][8]
    z=table('Резерв_05.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(key(normalize(parse(s)))for s in u['Состав, ат.%']))==34
    assert u.iloc[:,2:5].ne('').sum().tolist()==[11,12,11] and u['Система'].nunique()==15
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==18
    table('Отбор_01–05.csv',tests,W/'Отбор_01.csv')
    print('Reserve: 34 distinct compositions, 15 systems, 18 protocols, numeric/bound/size 11/12/11, eligible 0')
def validate():
    hashes=js(L/'locked.json')
    for p,v in hashes['inputs'].items():assert sha(p)==v,p
    for p,v in hashes['files'].items():assert sha(L/p)==v,p
    for p,v in js(T/'inputs.json').values():assert sha(T/p)==v,p
    x=rd(T/'group_refs.csv')
    assert len(x)==18 and len(rd(T/'forward.csv').doi.unique())==278 and len(rd(T/'r21_context.csv'))==105
    assert (x.delta_r21_minus_primary=='0.0').sum()==15
    assert set(x.loc[x.delta_r21_minus_primary.isin(['-0.5','0.5']),'formula'])=={'Co59Ta6B35','Co58Ta7B35'}
    assert len(rd(L/'PolyU_trace.csv'))==181 and len(rd(L/'PolyU_after762.csv'))==8 and len(rd(L/'PolyU_after790.csv'))==2
    pts=rd(A/'comparison.csv');assert len(pts)==30 and pts.registered_formula.iloc[0]=='Ho2Co3Al9'
    assert abs(float(pts.L1_atpct.iloc[0])-3.4135338346)<1e-8
    deposits=rd(A/'deposits.csv')
    assert deposits.loc[deposits.data_DOI.ne(''),'queue'].value_counts().to_dict()=={'62':5,'63':2}
    q=rd(Q/'Очередь_09.csv',';')
    assert len(q)>=47 and q.DOI.str.lower().is_unique
    for v,p in [('69',L/'LuCrossref.json'),('70',T/'Lou03.json')]:
        row=q[q['№']==v].iloc[0];m=js(p)['message']
        assert m['DOI'].lower()==row.DOI.lower() and m['title'][0]in row['Статья']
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
    screen.check();screen.audit();trace.trace();visual.check()
    ho_replay.run(False);c15.main();region.calc()
    if record:
        assert len(q)==47 and (q['Приоритет']=='Первая очередь').sum()==8
        root=P.cwd()
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w05.csv',W/'catalog/ci4c00873_si_002.xlsx',P('raw/rcoff/D12.zip'),P('round6/light/Walt2612.pdf'),R/'Резерв.csv',R/'observations.csv',P('round7/structural/models.json'),P('round3/transition/TaNiCo.pdf'),P('round4/light/TaNiCo.pdf'),P('round4/transition/notes.md'),P('round8/reserve.py')]
        paths+=list(map(P,js(L/'locked.json')['inputs']))
        paths+=[(T/p).resolve().relative_to(root)for p,v in js(T/'inputs.json').values()]
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=1,bounds=0,sample=3,approximate_within_numeric=1),new_full=0,additions=1,binary_endpoints=2,solution_points=7,structural_cases=72,C15_tests=158,doi_added=[69,70],doi_count=47,datacite_unique=594,sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w05 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
