"""Recompute all stage ten results locally and check the permanent files. No network."""
from round8.strict import P,R,data,historic,normalize,key,parse,write,js,sha
from round9.w10 import plan,rank,ir,crystal,silver,additional
from round9.w10.supp import audit,screen
from datetime import datetime,timezone
from urllib.parse import unquote
import pandas as pd,numpy as np,re,sys,json
D=plan.D;W=D.parent;A=plan.A;L=D/'maps';T=D/'rods';I=D/'supp';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv;draft='--draft'in sys.argv
oldfiles=[W/'Резерв_01.csv']+[W/f'w{k:02}/Резерв_{k:02}.csv'for k in range(2,10)]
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
    assert len(seen)==92
    earlier={k.lower()for k in d|set(strict.originating_doi)}
    avoid=block|h|set(strict.system)|{'B-Co-Ta','Cu-Ga-La'}
    rows=[];doi='10.1016/j.actamat.2023.119064'
    assert rd(T/'reserve.csv').empty
    for v in rd(L/'reserve.csv').itertuples(index=False):
        p=parse(v.formula);s=v.system
        assert s=='Cu-S-Zr' and p['S']in (.5,1.5,2.5)and p['Cu']==p['Zr']==(100-p['S'])/2
        assert s not in avoid and not any(set(p)<=a for a in sup)
        assert standard(v.formula)not in c|seen|set(strict.duplicate_group)
        seen.add(standard(v.formula))
        assert (L/v.asset).stat().st_size>1000 and doi in v.locator and doi not in earlier
        assert v.protocol and v.note and v.url.startswith('https://')and v.kind=='sample'and v.Dmm=='2'
        rows.append([s,v.formula,'','',v.Dmm,v.protocol,v.url,v.locator,v.note,v.earlier_proxy,'https://doi.org/'+doi])
    assert len(rows)==3
    z=table('Резерв_10.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(standard(s)for s in u['Состав, ат.%']))==66
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,22,31] and u['Система'].nunique()==31
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==40 and len(u[u['Система']=='Cu-S-Zr'])==7
    table('Отбор_01–10.csv',tests,W/'Отбор_01.csv')
    print('Reserve 66 compositions across 31 systems, 40 system/protocol groups. Numeric/bound/size 13/22/31, eligible 0')
def files():
    for p,filename,col in [(T,'sources','name'),(L,'downloads','name'),(A,'sources','source'),(A,'locators','source'),(A,'manifest','file')]:
        for row in rd(p/(filename+'.csv')).to_dict('records'):
            if row['sha256']:assert sha(p/row[col])==row['sha256'],row[col]
    for name,h in js(L/'locked.json').items():assert sha(L/name)==h,name
    assert len(rd(L/'markers.csv'))==19
    assert set(rd(L/'Baj_review.csv').R11_exact_all)=={'1'} and len(rd(L/'Baj_review.csv'))==8
    cross=rd(L/'crossref.csv')
    assert (len(cross),sum(cross.match_id!=''))==(13,12)
    xu=rd(I/'extracted.csv').query("ref=='[117]'")
    assert list(cross.formula)==list(xu.formula)and list(cross.label_S1_mm.astype(float))==list(xu.diameter.astype(float))
    assert len(rd(T/'hold.csv'))==3 and len(rd(T/'Gao_xrd.csv'))==6
    assert len(rd(A/'retired.csv'))==1 and rd(A/'retired.csv').phase.iloc[0]=='mu_Nb_rich'
    assert len(rd(A/'Nb-Ni-Sb.csv'))==19
    assert len(rd(A/'Ni-P-Ta.csv'))==34
    assert len(js(I/'web.json'))==20
    cif=(I/'1523325.cif').read_text(encoding='utf8')
    assert all(z in cif for z in ['Ir0.6 Ni0.4 Ta3','Ni1 Ni 0 0 0 0.4','Ir1 Ir 0 0 0 0.6','Ta1 Ta 0.25 0 0.5 1'])
    assert rd(I/'pending.csv').formula.nunique()==31
    print('Verified source hashes and primary/secondary comparisons')
def queue():
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w10.csv',';')
    assert len(new)==4
    for i,(v,p)in enumerate(zip(new.itertuples(),[I/'ref3396.json',A/'TaP_21_c.json',A/'NbSb_05_c.json',I/'ref6292.json'])):
        m=js(p)['message']
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family']in v.Статья and int(v[1])==85+i
    if record:
        assert not(q['№']=='28').any()and len(q)==64
        assert (q['Приоритет']=='Первая очередь').sum()==8 and (q['Добавлена']=='да').sum()==33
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
    plan.main();screen.main();audit.main()
    crystal.section();rank.main();silver.main();ir.main();additional.main()
    assert len(rd(D/'ir_pairs.csv'))==45 and len(rd(D/'projection.csv'))==704
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w10.csv',R/'Резерв.csv',R/'mining/excluded.txt']+oldfiles+audit.prior+audit.refs+list(audit.dups.values())
        paths+=list(map(P,js(D/'plan.json')['sha256']))
        paths+=list(map(P,rd(I/'archive.csv').source))
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=0,sample=3),new_full_strict=0,partial_1070K=['Ni-P-Ta','Nb-Ni-Sb'],unverified_full_drawing=['Ir-Ni-Ta'],controls=plan.systems,supplements_scanned=5074,new_systems_screened=17,doi_added=[85,86,87,88],doi_count=len(q),sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w10 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
