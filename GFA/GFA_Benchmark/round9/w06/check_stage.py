"""Offline cross-check and single recording of the sixth wave."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w06 import geometry,variants,pairs
from round9.w06.minor import mine,evidence
from round9.w06.nbni import audit
import json
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys
W=P('round9');D=W/'w06';A=D/'phase';L=D/'cu';T=D/'ni';Q=P('literature_request')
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
    old=[rd(p,';')for p in (W/'Резерв_01.csv',W/'w02/Резерв_02.csv',W/'w03/Резерв_03.csv',W/'w04/Резерв_04.csv',W/'w05/Резерв_05.csv')]
    archive=rd(R/'Резерв.csv',';')
    seen={key(normalize(parse(s)))for s in archive['Состав, ат.%']}
    rows=[]
    for folder in (L,T,D/'minor'):
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in block|h|set(strict.system) and not any(set(p)<=a for a in sup)
            assert key(normalize(p))not in c|seen|set(strict.duplicate_group)
            origin={'Cu57Zr38Ta5':('cn100445413c','1','sample','https://patents.google.com/patent/CN1958831A/en'),
                    'Ni59.2Ta38.8P2':('10.1016/j.actamat.2023.118968','2','exact','https://doi.org/10.22028/d291-46373'),
                    'Ni57Ta38P5':('10.1016/s0921-5093(00)01587-2','2','sample','https://doi.org/10.2320/matertrans.45.131'),
                    'Nd50Fe40Si10':('10.2320/matertrans.42.670','1.8','sample','https://doi.org/10.1016/s0921-5093%2800%2901596-3')}
            src,size,cat,link=origin[v.formula]
            assert src in v.locator.lower()and src not in {x.lower()for x in d|set(strict.originating_doi)}
            assert (folder/v.asset).stat().st_size>1000 and v.locator and v.protocol
            # Preserve the reported patent D for >=70 vol.% only in the size column.
            assert v.Dmm==size
            if folder==L:assert v.kind=='exact'and '70 об.%'in v.note and cat=='sample'
            else:assert cat==v.kind
            note=('Размер по иному критерию. ' if folder==L else '')+v.note
            rows.append([s,v.formula,v.Dmm if cat=='exact'else '','',v.Dmm if cat=='sample'else '',v.protocol,v.url,v.locator,note,v.earlier_proxy,link])
    assert len(rows)==4
    z=table('Резерв_06.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(key(normalize(parse(s)))for s in u['Состав, ат.%']))==38
    assert u.iloc[:,2:5].ne('').sum().tolist()==[12,12,14] and u['Система'].nunique()==18
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==22
    table('Отбор_01–06.csv',tests,W/'Отбор_01.csv')
    print('Reserve 38 distinct compositions, 18 systems, 22 protocols, numeric/bound/size 12/12/14, incl. one size under a different criterion, eligible 0')
def validate():
    hashes=js(L/'locked.json')
    for p,v in hashes['inputs'].items():assert sha(p)==v,p
    for p,v in hashes['files'].items():assert sha(L/p)==v,p
    for p,v in js(T/'inputs.json').items():assert sha(T/p)==v,p
    x=rd(L/'CN100_table1.csv')
    assert len(x)==34 and x.screen.value_counts().to_dict()=={'4+':20,'762':12,'binary':1,'single claim':1}
    assert x.loc[x.screen.eq('single claim'),'formula'].tolist()==['Cu57Zr38Ta5']
    y=rd(T/'sources.csv')
    assert len(y)==243 and (y.sha256!='').sum()==208
    for r in y.itertuples():
        if r.sha256:assert sha(T/r.name)==r.sha256,r.name
    cites=[rd(T/(s+'.csv')).doi.str.lower()for s in ['forward','exforward','kawacitations']]
    assert [len(c)for c in cites]==[242,806,78]and len(set(pd.concat(cites))-{''})==1005
    logs=[json.loads(t)for t in (A/'download.jsonl').read_text(encoding='utf8').splitlines()]
    assert sum('sha256'in p for p in logs)==147
    for p in logs:
        if p.get('sha256'):assert sha(A/p['path'])==p['sha256'],p['path']
    obs=rd(A/'fig11a_check.csv')
    assert len(rd(A/'comparison.csv'))==27
    assert len(obs)==8 and abs(float(obs.loc[obs.label.eq('MgYbZn5'),'apparent_Zn'].iat[0])-76.0913)<0.001
    st=rd(A/'other.csv').query('category=="calculated 590 K stable"')
    assert set(st.formula)=={'Mg','Yb','Zn','YbMg2','MgZn2','YbZn2','MgYbZn4','MgYbZn5'}
    q=rd(Q/'Очередь_09.csv',';')
    assert len(q)>=49 and q.DOI.str.lower().is_unique
    for v,p in [('71',T/'Kawa01.json'),('72',D/'nbni/Kuball.json')]:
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
    result=mine.mine();evidence.check();audit.check()
    assert len(result)==10274 and sum(bool(x[0])for x in result)==10103
    geometry.main();variants.main();pairs.check()
    z=pd.read_csv(D/'variants.csv')
    assert len(z)==174 and (z.Hit2==1).all()and np.allclose(z.C,33/39)
    assert z.query("scope=='structural'").score_change.max()<1e-10
    c=pd.read_csv(D/'counterfactual.csv')
    assert len(c)==2 and np.allclose(c.lead,.16325226)and np.max(abs(c[['error','gap']].values))<1e-11
    l=pd.read_csv(D/'partition.csv')
    assert len(l)==54 and np.allclose([l.C.min(),l.C.max()],[30/39,35/39])
    if record:
        assert len(q)==49 and (q['Приоритет']=='Первая очередь').sum()==8
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w06.csv',W/'w04/pt/US11384417B2.html',W/'w04/pt/sulfur.csv',R/'Резерв.csv',R/'observations.csv']
        paths+=list(map(P,js(L/'locked.json')['inputs']))
        paths+=[(T/p).resolve().relative_to(P.cwd())for p in js(T/'inputs.json')]
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=1,bounds=0,sample=3,alternative_criterion_within_sample=1),new_full=0,phase_replacements=4,structural_cases=168,pressure_cases=4,model_cases=2,extra_grid=20301,doi_added=[71,72],doi_count=49,sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w06 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()


