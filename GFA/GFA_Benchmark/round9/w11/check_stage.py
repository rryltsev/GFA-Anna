"""Recompute all stage eleven results locally and check the permanent files. No network."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w11 import plan,abstracts,ranges,sr,orchid,maps,gd,review
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys,json
D=plan.D;W=D.parent;A=plan.A;L=D/'lanthanides';T=D/'noble';I=D/'supp';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv;draft='--draft'in sys.argv
oldfiles=[W/'Резерв_01.csv']+[W/f'w{k:02}/Резерв_{k:02}.csv'for k in range(2,11)]
def rd(path,sep=','):
    return pd.read_csv(path,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def table(name,rows,prototype):
    z=pd.DataFrame(rows,columns=rd(prototype,';').columns)
    if (record or draft)and not(D/name).exists():z.to_csv(D/name,sep=';',encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(D/name,';'),z.astype(str))
    return z
def standard(v):return key(normalize(parse(v)))
def reserve():
    strict,_=data();assert len(strict)==120 and strict.system.nunique()==9
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762
    old=[rd(p,';')for p in oldfiles];archive=rd(R/'Резерв.csv',';')
    seen={standard(s)for s in pd.concat([archive,*old])['Состав, ат.%']}
    assert len(seen)==95
    earlier={k.lower()for k in d|set(strict.originating_doi)}
    avoid=block|h|set(strict.system)|{'B-Co-Ta','Cu-Ga-La'}
    rows=[]
    us={4:'Pt76P20B4',5:'Pt80P12.5Si7.5',6:'Pt75Si20B5',7:'Pt71Cu6Si23',8:'Pt71Ni6Si23',9:'Pt71Co6Si23',11:'Pt75Cr5P20',12:'Pt65Ni9B26'}
    for folder in [T,L]:
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert abs(sum(p.values())-100)<1e-8 and len(p)==3 and min(p.values())>0 and s=='-'.join(sorted(p))
            assert s not in avoid and not any(set(p)<=a for a in sup)
            assert standard(v.formula)not in c|seen|set(strict.duplicate_group)
            seen.add(standard(v.formula))
            assert v.protocol and v.note and v.url.startswith('https://') and (folder/v.asset).stat().st_size>900
            if v.formula in us.values():
                k=next(i for i,x in us.items()if x==v.formula)
                assert v.Dmm=='<0.5'and v.kind=='bound'and 'US8361250B2'in v.locator and 'Example '+str(k)+'.'in v.locator
            elif v.formula=='Cu55Hf40Ga5':
                assert v.kind=='bound'and v.Dmm=='>=1'and 'EP1548143B1'in v.locator
            else:assert v.formula=='Tb56Co20Al24'and v.kind=='sample'and v.Dmm=='3'and 'CN1900347A'in v.locator
            rows.append([s,v.formula,'',v.Dmm.replace('>=','≥')if v.kind=='bound'else '',v.Dmm if v.kind=='sample'else '',v.protocol,v.url,v.locator,v.note,v.earlier_proxy,''])
    assert len(rows)==10
    z=table('Резерв_11.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(standard(s)for s in u['Состав, ат.%']))==76
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,31,32] and u['Система'].nunique()==40
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==50
    table('Отбор_01–11.csv',tests,W/'Отбор_01.csv')
    assert len(seen)==105
    print('Reserve 76 compositions across 40 systems, 50 protocols. Numeric/bound/size 13/31/32, eligible 0')
def files():
    for r in rd(A/'manifest.csv').itertuples():assert sha(A/r.path)==r.sha256,r.path
    for nm,h in js(L/'locked.json').items():assert sha(L/nm)==h,nm
    for r in rd(T/'sources.csv').itertuples():
        if r.sha256:assert sha(T/r.name)==r.sha256,r.name
    assert len(rd(T/'masked_CuPPt.csv'))==8 and js(T/'audit.json')['patent_publications']==527
    assert len(rd(L/'network.csv'))==2887
    assert len(rd(A/'Ir_comparison.csv'))>4
    x=rd(L/'sm_primary.csv')
    assert x.iloc[0].formula=='Sm55Al25Co20' and x.iloc[0].reported_mm=='2' and 'critical diameter'in x.iloc[0].category
    assert 'Sm55Al25Co20'in set(rd(R/'Резерв.csv',';').iloc[:,1])
    a=[json.loads(s)for s in (I/'access.jsonl').read_text(encoding='utf8').splitlines()]
    for r in a:
        if 'sha256'in r:assert sha(I/r['name'])==r['sha256'],r['name']
        else:assert r['error']
    assert len(a)==135 and sum('sha256'in r for r in a)==89
    assert len(js(I/'web.json'))==62
    assert len(rd(D/'abstracts.csv'))==1346
    for n in [1511145,1511146]:
        assert "'B Fe14 Pr2'" in (I/(str(n)+'.cif')).read_text(encoding='utf8')
    assert "'B6 Fe2 Nd5'"in (I/'1511607.cif').read_text(encoding='utf8')
    for s in ['Al70Co20Ti10','Al70Cu20Mo10','Al70Fe20Hf10','Al70Ni20V10','Al70Co20Hf10']:
        a=rd(W/'w10/supp/pending.csv').query("formula==@s")
        assert len(a)==1 and a.iloc[0].secondary_rows.endswith('=0.02')
    print('Literature, phase sources and controls OK')
def queue():
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w11.csv',';')
    assert len(new)==8
    src=[js(I/(nm+'.json'))['message']for nm in ['guo1','guo2','ts1','cnref0','cn_zhou','pr20','sr26ref']]+[js(A/'Ni18_c.json')['message']]
    for i,(v,m)in enumerate(zip(new.itertuples(),src)):
        if 'items'in m:m=m['items'][1 if i==3 else 0]
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family'].lower()in v.Статья.lower()and int(v[1])==89+i
        assert v.Ссылка=='https://doi.org/'+v.DOI
    if record or draft:
        assert not(q['№']=='28').any()and len(q)==72
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==41
        assert set(new.DOI)<=set(q.DOI)
        for title,extract in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
            assert set((Q/(title+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(extract.DOI)
    return q
def links():
    for p in D.rglob('*.md'):
        for ln in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
            if ln.startswith(('https:','http:','#')):continue
            f0=p.parent/unquote(ln.strip('<>').split('#')[0])
            if f0==manifest and (record or draft):continue
            assert f0.is_file()and f0.stat().st_size,(p,ln)
def main():
    if record:assert not manifest.exists()
    reserve();q=queue();files();links()
    if draft:return
    sys.argv=sys.argv[:1]
    abstracts.main();review.main();ranges.main();sr.main();orchid.main();maps.main();gd.main()
    assert len(rd(D/'Co_map.csv'))==92 and len(rd(D/'Pr_points.csv'))==12
    assert len(rd(D/'Sr_table.csv'))==92 and len(rd(D/'Ir_results.csv'))==83
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w11.csv',R/'Резерв.csv',R/'mining/excluded.txt']+oldfiles+[W/'w10/Отбор_01–10.csv',W/'w10/rods/index.csv',W/'w10/supp/literature.csv',W/'w09/method/papers.csv',W/'w10/supp/pending.csv',W/'w10/supp/3579_mmc1.xlsx']
        for nm in ['plan','extra','mapplan','gdplan']:paths+=list(map(P,js(D/(nm+'.json'))['sha256']))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=9,sample=1),new_full_strict=0,new_experimental_maps_provisional={'Co-Nb-Ni':[1200,1375]},new_model_maps={'B-Fe-Pr':298,'Mg-Sr-Zn':573},registered_tests=['plan','extra','mapplan','gdplan'],doi_added=list(range(89,97)),doi_count=len(q),sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w11 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
