"""Offline cross-check and single recording of the eighth wave."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w08 import carbon,variants,edge,photos
from round9.w08.cross import index,review,visual
from round9.w08.cross import next as shortlist
import json
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys
W=P('round9');D=W/'w08';A=D/'phase';L=D/'cu';T=D/'ni';I=D/'cross';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv
def rd(path,sep=','):
    return pd.read_csv(path,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def table(name,rows,prototype):
    z=pd.DataFrame(rows,columns=rd(prototype,';').columns)
    if (record or "--draft"in sys.argv)and not(D/name).exists():z.to_csv(D/name,sep=';',encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(D/name,';'),z.astype(str))
    return z
def reserve():
    strict,_=data();assert len(strict)==120 and strict.system.nunique()==9
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762
    old=[rd(p,';')for p in (W/'Резерв_01.csv',W/'w02/Резерв_02.csv',W/'w03/Резерв_03.csv',W/'w04/Резерв_04.csv',W/'w05/Резерв_05.csv',W/'w06/Резерв_06.csv',W/'w07/Резерв_07.csv')]
    archive=rd(R/'Резерв.csv',';')
    seen={key(normalize(parse(s)))for s in archive['Состав, ат.%']}
    rows=[]
    for folder in (T,L):
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in block|h|set(strict.system) and not any(set(p)<=a for a in sup)
            assert key(normalize(p))not in c|seen|set(strict.duplicate_group)
            assert s=='Co-Ni-Ta' and folder==T
            src,size,cat,link='cn102094157b','1','sample','https://doi.org/10.1016/j.jnoncrysol.2011.01.020'
            assert src in v.locator.lower()and src not in {x.lower()for x in d|set(strict.originating_doi)}
            assert (folder/v.asset).stat().st_size>1000 and v.locator and v.protocol
            assert v.Dmm==size and cat==v.kind
            rows.append([s,v.formula,*[size if cat==k else '' for k in ['exact','bound','sample']],v.protocol,v.url,v.locator,v.note,v.earlier_proxy,link])
    assert len(rows)==7 and not len(rd(L/'reserve.csv'))
    z=table('Резерв_08.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(key(normalize(parse(s)))for s in u['Состав, ат.%']))==51
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,14,24] and u['Система'].nunique()==21
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==27
    table('Отбор_01–08.csv',tests,W/'Отбор_01.csv')
    print('Reserve 51 distinct compositions, 21 systems, 27 protocols, numeric/bound/size 13/14/24, eligible 0')
def graph():
    df={}
    for p,k,v in [(I/'papers.csv','doi','central'),(L/'links.csv','doi','Cu'),(T/'graph.csv','key','Ni'),(L/'bulk_titles.csv','doi','Cu_titles')]:
        for row in rd(p).to_dict('records'):
            doi=row[k].strip().lower()
            if not doi.startswith('10.'):continue
            d=df.setdefault(doi,dict())
            d[v]=row['title']
    by=[(doi,max(a.values(),key=len),'|'.join(a.keys()),len(a))for doi,a in sorted(df.items())]
    a=pd.DataFrame(by,columns=['doi','title','index','n'])
    dest=D/'union.csv'
    if ('--draft'in sys.argv or record)and not dest.exists():a.to_csv(dest,index=False,encoding='utf-8-sig')
    pd.testing.assert_frame_equal(rd(dest),a.astype(str))
    print('DOI union',len(a),'multiple indexes',sum(a.n>1),'occurrences by index',a.n.sum())
def validate():
    X=I/'extra'
    ex=js(X/'extraction.json')
    assert sha(X/ex['pdf'])==ex['sha256']
    blocks=[json.loads(x)for x in (X/'blocks.jsonl').read_text(encoding='utf8').splitlines() if x]
    assert len(blocks)==len(set(a['id']for a in blocks))==5
    assert sorted(set(x['page']for x in blocks))==ex['selected']
    for v in blocks:
        assert (X/v['asset']).is_file()and v['content']in (X/'document.md').read_text(encoding='utf8')
    for line in (X/'access.jsonl').read_text(encoding='utf8').splitlines():
        v=json.loads(line)
        if v.get('sha256'):assert sha(X/v['name'])==v['sha256']
    assert '1da9194b-a649-4356-b2ac-2fe445a996a9' in (X/'Shao21.html').read_text(encoding='utf8')
    check=rd(D/'Сверка_Dy.csv',';');form=check.iloc[:,1].tolist()
    assert check.iloc[:,3].tolist()==['3','4','10','3']and (check.iloc[:,-1]=='нет').all()
    assert key(normalize(parse(form[0])))==key(normalize(parse(form[1])))
    assert [len(parse(v))for v in form]==[3,3,4,4]
    assert js(X/'key1278.json')['message']['reference'][28]['DOI']==check.iloc[0,2]
    assert ex['doi']==check.iloc[1,2]
    r=rd(W/'Резерв_01.csv',';')
    assert r.loc[r.iloc[:,1]==form[0]].iloc[0,2]=='3'
    assert len(rd(D/'union.csv'))==3932 and rd(D/'union.csv').doi.is_unique
    for f,h in js(T/'locked.json').items():assert sha(T/f)==h,f
    for a in rd(T/'prior_sources.csv').itertuples():assert sha(a.local)==a.sha256
    for f,h in js(L/'audit.json')['sha256'].items():assert sha(L/f)==h,f
    for folder,n in [(T,238),(L,230)]:
        x=rd(folder/'sources.csv')
        assert (x.sha256!='').sum()==n
        for a in x.itertuples():
            if a.sha256:assert sha(folder/a.name)==a.sha256,a.name
    assert len(rd(T/'graph.csv'))==770 and len(rd(L/'links.csv'))==659 and len(rd(L/'bulk_titles.csv'))==1422
    assert len(rd(L/'status.tsv','\t'))==34
    compare=rd(T/'Meng_crosscheck.csv')
    assert compare[compare.same_Table1_TgTx=='True'].example.tolist()==['5','6','10','12']
    new=compare[compare.example.astype(int)>=6]
    assert new.formula.tolist()==rd(T/'reserve.csv').formula.tolist()
    assert new.patent_Tg_K.astype(int).tolist()==[1005,1000,1002,996,991,985,980]
    assert new.patent_Tx_K.astype(int).tolist()==[1035,1032,1028,1028,1027,1019,1015]
    b=pd.read_csv(L/'mass_check.csv')
    x=b[['Cu_g','Zr_g','Zn_g']].values/b[['Cu_g_mol','Zr_g_mol','Zn_g_mol']].values
    np.testing.assert_allclose(100*x/x.sum(axis=1)[:,None],b[['Cu_at_pct','Zr_at_pct','Zn_at_pct']],rtol=0,atol=1e-6)
    logs=[json.loads(t)for t in (A/'download.jsonl').read_text(encoding='utf8').splitlines()]
    good=[p for p in logs if p.get('sha256')and p['size']>0]
    assert len(good)==174
    for p in good:
        name=p['path'];name=name+'.html'if name=='Rav.pdf'else name
        assert sha(A/name)==p['sha256'],name
    for p in rd(A/'verified.csv').itertuples():
        if p.local:assert sha(A/p.local)==p.sha256
    for name,n in [('locators',39),('cif_check',7),('segments',176),('comparison',8),('comparison_split',2),('comparison_calculated',9)]:
        assert len(rd(A/(name+'.csv')))==n
    assert len(rd(I/'papers.csv'))==1665 and len(rd(I/'linked.csv'))==2541
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w08.csv',';')
    for k,(v,p)in enumerate(zip(new.itertuples(),['Gesing','ph8','Simon','Sac'])):
        m=js(A/(p+'_c.json'))['message']
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family']in v.Статья and int(v[1])==75+k
    if record:
        assert not (q['№']=='28').any()and len(q)==54
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==23
        assert set(new.DOI)<=set(q.DOI)
        for title,extract in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
            assert set((Q/(title+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(extract.DOI)
    for p in D.rglob('*.md'):
        for ln in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
            if ln.startswith(('https:','http:','#')):continue
            f=p.parent/unquote(ln.strip('<>').split('#')[0])
            if f==manifest and (record or '--draft'in sys.argv):continue
            assert f.is_file()and f.stat().st_size,(p,ln)
    return q
def main():
    if record:assert not manifest.exists()
    reserve();graph();q=validate()
    if '--draft'in sys.argv:return
    sys.argv=sys.argv[:1]
    index.build();review.main();visual.main();shortlist.main()
    carbon.main();variants.main();edge.main()
    photos.main(tight=True);photos.main();photos.main(extra=True)
    for name in ['aligned','contrast']:
        a=pd.read_csv(D/(name+'.csv'))
        assert len(a)==32 and a.query("Wu16=='c'").sort_values('raw_r').iloc[-1].Wu15=='f'
    assert a.query("Wu16=='c' and Wu15=='f'").centre_r.iloc[0]>.78
    assert len(rd(D/'subsets.csv'))==2048 and len(rd(D/'proof.csv'))==156
    z=pd.read_csv(D/'cases.csv')
    assert len(z)==504 and sum(z.kind=='grid')==384 and (z.spread<1e-8).all()
    assert np.allclose(z.C,.5)and np.allclose(z.Hit2,.9)and np.all(z.ties==6)
    for n in ('centres','split_centres'):
        a=pd.read_csv(D/(n+'.csv'))
        assert a.error.max()<1.e-12 and a.balance.max()<1.e-15
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w08.csv',R/'mining/wu16_2.jpg',R/'Резерв.csv',W/'transition/reserve.csv',W/'transition/CZSegr4.jpg',W/'transition/CZSegr1.jpg',W/'Резерв_01.csv',W/'w07/Резерв_07.csv']
        paths+=list(map(P,rd(T/'prior_sources.csv').local))
        paths+=list(map(P,js(D/'plan.json')['sha256']))
        paths+=[(L/p).resolve().relative_to(P.cwd())for p in js(L/'audit.json')['sha256']]
        paths+=[(A/p).resolve().relative_to(P.cwd())for p in rd(A/'verified.csv').local if p]
        paths+=list(map(P,js(I/'baseline.json')))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=0,sample=7),new_full=0,phase_replacements=8,additional_alternatives=2,computed_only=9,grid=384,extrema=156,subsets=2048,vacancy=103,unique_doi=len(rd(D/'union.csv')),doi_added=[75,76,77,78],doi_count=54,sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w08 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
