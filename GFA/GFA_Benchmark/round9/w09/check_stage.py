"""Offline verification of the ninth wave. --draft only creates missing tables, --record freezes the complete stage once."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w09 import plan,section,bands,calculation,topology,erbium,measured
from round9.w09.method import audit,recheck
from datetime import datetime,timezone
from urllib.parse import unquote
from collections import Counter
import pandas as pd,numpy as np,re,sys,json
D=plan.D;W=D.parent;A=D/'phase';L=D/'rare';T=D/'ferro';I=D/'method';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv;draft='--draft'in sys.argv
oldfiles=[W/'Резерв_01.csv']+[W/f'w{k:02}/Резерв_{k:02}.csv'for k in range(2,9)]
def rd(path,sep=','):
    return pd.read_csv(path,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def table(name,rows,prototype=None):
    if prototype:
        z=pd.DataFrame(rows,columns=rd(prototype,';').columns);sep=';'
    else:z=rows;sep=','
    if (record or draft)and not(D/name).exists():z.to_csv(D/name,sep=sep,encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(D/name,sep),z.astype(str))
    return z
def standard(v):return key(normalize(parse(v)))
def reserve():
    strict,_=data();assert len(strict)==120 and strict.system.nunique()==9
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762 
    old=[rd(p,';')for p in oldfiles];archive=rd(R/'Резерв.csv',';')
    seen={standard(s)for s in pd.concat([archive,*old])['Состав, ат.%']}
    assert len(seen)==80
    earlier={k.lower()for k in d|set(strict.originating_doi)}
    avoid=block|h|set(strict.system)|{'B-Co-Ta','Cu-Ga-La'}
    rows=[]
    for folder in (T,L,I):
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7 and '-'.join(sorted(p))==s
            assert s not in avoid and not any(set(p)<=a for a in sup)
            assert standard(v.formula)not in c|seen|set(strict.duplicate_group)
            seen.add(standard(v.formula))
            link=''
            if folder==T:
                assert ('B'in p and p['B']==22 and p['Fe']==72)
                src='cn100477025c' if 'Yb'in p else 'us20050263216a1'
                cat='bound';size='>=2' if 'Sc'in p else '>=1' if 'Yb'in p else '<0.5'
                assert src in v.url.lower()
                link='https://doi.org/10.1063/1.1901808'
            elif folder==L:
                cat='sample'
                size,src={'Al-Co-Tm':('3','10.1016/j.jnoncrysol.2012.05.008'),'Al-Er-Ni':('1','10.1016/j.jnoncrysol.2011.10.019'),'Al-Ni-Tb':('2','10.1016/j.scriptamat.2022.115017')}[s]
                link='https://doi.org/'+src
            else:
                assert s=='Al-Co-Sm'and v.formula=='Sm56Al26Co18'
                cat='sample';size='2';src='cn102605299a';link='https://doi.org/10.1016/j.jallcom.2013.11.077'
            assert src in v.locator.lower()and src not in earlier,src
            assert (folder/v.asset).stat().st_size>1000 and v.locator and v.protocol and v.note and v.url.startswith('https://')
            assert v.Dmm==size and cat==v.kind
            rows.append([s,v.formula,*[size if cat==k else ''for k in ['exact','bound','sample']],v.protocol,v.url,v.locator,v.note,v.earlier_proxy,link])
    assert len(rows)==12
    z=table('Резерв_09.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(standard(s)for s in u['Состав, ат.%']))==63
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,22,28] and u['Система'].nunique()==31
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==39
    table('Отбор_01–09.csv',tests,W/'Отбор_01.csv')
    print('Reserve 63 compositions across 31 systems, 39 system/protocol groups; numeric/bound/size 13/22/28, eligible 0')
def graph():
    df={}
    for p,k,v in [(I/'papers.csv','doi','method'),(L/'network.csv','key','rare'),(T/'index.csv','doi','ferro'),(L/'SEU.csv','doi','SEU')]:
        for row in rd(p).to_dict('records'):
            doi=row[k].strip().lower()
            if not doi.startswith('10.'):continue
            d=df.setdefault(doi,dict())
            d[v]=row['title']
    known=set().union(*(set(rd(p).doi.str.lower())for p in audit.inputs[:2]))
    by=[(doi,max(a.values(),key=len),'|'.join(a.keys()),len(a),int(doi in known))for doi,a in sorted(df.items())]
    a=table('union.csv',pd.DataFrame(by,columns=['doi','title','index','n','prior06or08']))
    assert a.doi.is_unique
    print('DOI union',len(a),'multiple',sum(a.n>1),'occurrences',a.n.sum(),'outside w06/minor & w08 union',sum(a.prior06or08==0))
    return a
def validate_sources():
    for f,h in js(L/'locked.json').items():assert sha(L/f)==h,f
    for a in rd(L/'prior_sources.csv').itertuples():assert sha(a.local)==a.sha256
    for a in rd(T/'primary_files.csv').itertuples():assert sha(a.file)==a.sha256 and sha(T/a.image)==a.sha256_image
    for folder in (T,L):
        for a in rd(folder/'sources.csv').itertuples():
            if a.sha256:assert sha(folder/a.name)==a.sha256,a.name
    assert len(rd(T/'index.csv'))==1196 and len(rd(L/'network.csv'))==1356 and len(rd(T/'screen.csv'))==34
    t=rd(T/'table5.csv');accepted=t[t.decision=='reserve']
    assert Counter(accepted.conservative_bound_mm)=={'<0.5':6,'>=2':1,'>=1':1}
    assert set(zip(accepted.formula,accepted.conservative_bound_mm))==set((a.formula,a.Dmm)for a in rd(T/'reserve.csv').itertuples())
    assert set(rd(W/'w08/cross/next.csv').publication)-set(rd(I/'patents.csv').publication)=={'CN106676432A','CN106906432B','DE2861328D1','CN109457166B'}
    assert len(rd(T/'hu_excluded.csv'))==7
    assert js(T/'Dual_refs.json')['message']['reference'][41]['DOI']=='10.1063/1.1901808'
    r=pd.read_csv(L/'trace_check.csv')
    assert len(r)==18 and np.all(r.pixels==980) and sum(r.fixed_r>.72)==2 and max(r.loc[r.fixed_r<.72,'max_r'])<.107
    assert len(rd(L/'conflicts.csv'))==12
    logs=[json.loads(t)for t in (A/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()]
    good={v['path']:v['sha256'] for v in logs if v['status']==200 and v.get('sha256')}
    for p,h in good.items():assert sha(A/p)==h,p
    for a in rd(A/'locators.csv').itertuples():
        if a.file and a.sha256:assert sha(A/a.file)==a.sha256,a.file
    assert len(rd(A/'Dy_partial.csv'))==10
    assert len(rd(A/'circle_check.csv'))==8
    F=D/'extra_phase'
    for n,h in js(F/'locked.json').items():assert sha(F/n)==h,n
    sub=rd(F/'selected_400.csv')
    sel=sub[sub.phase.isin(['tau8','tau11','tau12'])].reset_index(drop=True)
    ours=rd(D/'Er400_selected.csv')
    assert sel.alloy.equals(ours.row) and sel.phase.equals(ours.phase)
    for el in ['Al','Ni','Er']:
        assert sel['measured_'+el].equals(ours[el])
        assert sub.loc[sub.phase=='(Ni)','measured_'+el].tolist()==['']
    assert abs(float(rd(D/'Er400_centres.csv').iloc[1].Er_max)-.669710604215)<1e-10
    assert len(rd(D/'Er_centres.csv'))==14
    print('Phase inputs',len(good),'refs',len(rd(A/'locators.csv')))
def queue():
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w09.csv',';')
    assert len(new)==6
    for i,(v,p)in enumerate(zip(new.itertuples(),[A/'Sha17_c',A/'CNT19_c.json',I/'ref6.json',I/'ref0.json',A/'ElBdirect.json',D/'extra_phase/Er600.json'])):
        m=js(p)['message']
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family']in v.Статья and int(v[1])==79+i
    if record:
        assert not(q['№']=='28').any()and len(q)==60
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==29
        assert set(new.DOI)<=set(q.DOI)
        for title,extract in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
            assert set((Q/(title+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(extract.DOI)
    return q
def links():
    for p in D.rglob('*.md'):
        for ln in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8-sig')):
            if ln.startswith(('https:','http:','#')):continue
            f=p.parent/unquote(ln.strip('<>').split('#')[0])
            if f==manifest and (record or draft):continue
            assert f.is_file()and f.stat().st_size,(p,ln)
def main():
    if record:assert not manifest.exists()
    reserve();g=graph();q=queue();validate_sources();links()
    if draft:return
    sys.argv=sys.argv[:1]
    plan.main();audit.main();recheck.main();topology.main();section.main();bands.main();calculation.main();erbium.main();measured.main()
    assert len(rd(D/'bands.csv'))==13 and len(rd(D/'leave_marker.csv'))==58
    assert len(rd(D/'changed_pairs.csv'))==28 and len(rd(D/'predictions.csv'))==216
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w09.csv',R/'Резерв.csv',R/'mining/excluded.txt']+oldfiles+audit.inputs
        paths+=list(map(P,rd(T/'primary_files.csv').file))+list(map(P,rd(L/'prior_sources.csv').local))
        paths+=list(map(P,js(D/'plan.json')['sha256']))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=8,sample=4),new_full_strict=0,drawn_maps_reserve_K=[1200,1375],temperatures_partial_K=[1073,1173,1473],calculated_K=[1073,1173,1200,1375,1473],unique_doi=len(g),doi_added=[79,80,81,82,83,84],doi_count=len(q),sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w09 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()

