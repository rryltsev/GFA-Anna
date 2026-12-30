"""Recompute all stage twelve results locally and check the permanent files. No network."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w12 import rescan,descriptors,audit,cerr,wedge,ndla,freeze,design
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys,json
D=design.D;W=D.parent;A=design.A;L=D/'alloys';T=D/'patents';I=D/'supp';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv;draft='--draft'in sys.argv
oldfiles=[W/'Резерв_01.csv']+[W/f'w{k:02}/Резерв_{k:02}.csv'for k in range(2,12)]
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
    assert len(seen)==105
    earlier={k.lower()for k in d|set(strict.originating_doi)}
    avoid=block|h|set(strict.system)|{'B-Co-Ta','Cu-Ga-La'}
    rows=[]
    for folder in [T,L]:
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert abs(sum(p.values())-100)<1e-8 and len(p)==3 and min(p.values())>0 and s=='-'.join(sorted(p))
            assert s not in avoid and not any(set(p)<=a for a in sup)
            assert standard(v.formula)not in c|seen|set(strict.duplicate_group)
            seen.add(standard(v.formula))
            assert v.protocol and v.note and v.url.startswith('https://') and (folder/v.asset).stat().st_size>900
            assert v.formula in ['Nd60Fe30Ga10','Nd70Fe20Ga10'] and v.kind=='sample'
            assert v.Dmm=='2'and 'US5725684A_17.png'==v.asset and 'Fig. 18'in v.locator
            rows.append([s,v.formula,'',v.Dmm.replace('>=','≥')if v.kind=='bound'else '',v.Dmm if v.kind=='sample'else '',v.protocol,v.url,v.locator,v.note,v.earlier_proxy,''])
    assert len(rows)==2
    z=table('Резерв_12.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(standard(s)for s in u['Состав, ат.%']))==78
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,31,34] and u['Система'].nunique()==41
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==51
    table('Отбор_01–12.csv',tests,W/'Отбор_01.csv')
    assert len(seen)==107
    print('Reserve 78 compositions across 41 systems, 51 protocols. Numeric/bound/size 13/31/34, eligible 0')
def files():
    for r in rd(A/'manifest.csv').itertuples():assert sha(A/r.file)==r.sha256,r.file
    assert len(rd(D/'formulas.csv'))==22508
    assert len(rd(D/'leads.csv'))==446
    assert len(rd(D/'Nd_773.csv'))==20
    assert len(rd(D/'La_x0.csv'))==5
    assert len(rd(D/'Ce_summary.csv'))==30
    assert rd(T/'registry.csv').publication.nunique()==527 and len(rd(L/'network.csv'))==2088
    assertions=js(T/'validation.json')
    assert assertions['match_all_csv'] and assertions['table_count']==22
    for folder,records in [(L,js(L/'locked.json')),(T,assertions['sha256'])]:
        for f,v in records.items():assert sha(folder/f)==v,f
    assert len(rd(T/'pdf_audit.csv'))==33
    assert len(rd(A/'manifest.csv'))==142
    p=P('round7/sources')
    texts=[rescan.pages(x)[2]for x in sorted(p.glob('zhang2014*.pdf'))]
    assert len(texts)==2
    assert any('annealed for 600 s at 800 K'in x and 'AlLa3, La3Al11, LaC2'in x and 'X = 0 3 562 621 820 952 59 0.59'in x for x in texts)
    assert any('La60Al30C10 3 562 621 820 952 59 0.59'in x for x in texts)
    a=[json.loads(s)for s in (I/'access.jsonl').read_text(encoding='utf8').splitlines()]
    for r in a:
        if 'sha256'in r:assert sha(I/r['name'])==r['sha256'],r['name']
        else:assert r['error']
    assert len(a)==308 and len(js(I/'web.json'))==18
    print('Responses with payloads',sum('sha256'in r for r in a),'/',len(a))
def queue():
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w12.csv',';')
    assert len(new)==7
    src=[js(I/'ce15.json')['message'],js(I/'Nd.json')['message'],js(I/'ndreview.json')['message']['items'][0]]+[js(A/(nm+'_c.json'))['message'] for nm in ['Grin90','Cho09','Ce14']]+[js(I/'ce41.json')['message']]
    for i,(v,m)in enumerate(zip(new.itertuples(),src)):
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family'].lower()in v.Статья.lower()and int(v[1])==97+i
        assert v.Ссылка=='https://doi.org/'+v.DOI
    if record or draft:
        assert not(q['№']=='28').any()and len(q)==79
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==48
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
    freeze.main();rescan.main();audit.main();descriptors.main();cerr.main();wedge.main();ndla.main()
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w12.csv',R/'Резерв.csv',R/'mining/excluded.txt']+oldfiles+[W/'w11/Отбор_01–11.csv',W/'w10/supp/literature.csv',W/'w10/supp/extracted.csv',W/'catalog/errors.csv',W/'catalog/leads.csv',W/'catalog/r01_BMG_PCA.xlsx_-_Sheet1.csv',W/'catalog/r17_final_dataset.csv']
        for nm in ['design','lock_Dmax','lock_H15']:paths+=list(map(P,js(D/(nm+'.json'))['sha256']))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=0,sample=2),new_full_strict=0,new_experimental_maps_provisional={'Fe-Ga-Nd':[773]},structural_checks={'Ce-Cu-Ga':[600,800]},doi_added=list(range(97,104)),doi_count=len(q),sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w12 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
