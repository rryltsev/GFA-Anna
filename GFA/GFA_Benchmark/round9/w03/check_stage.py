"""Verify w03 after local extraction. No download or model training."""
from round8.strict import P,R,save,write,lock,sha,js,historic,data,key,normalize,parse
from round9.w03.yb import register
from round9.w03.lit.audit import verify
from datetime import datetime,timezone
import re,sys,json
import pandas as pd,numpy as np
D=P('round9/w03');W=P('round9');Q=P('literature_request');file=D/'manifest.json'
def rd(p,sep=','):
    return pd.read_csv(p,sep=sep,keep_default_na=False,dtype=str,encoding='utf-8-sig')
def output(p,z):
    if '--record' in sys.argv:z.to_csv(p,index=False,sep=';',encoding='utf-8-sig')
    pd.testing.assert_frame_equal(rd(p,';'),z.astype(str).reset_index(drop=True))
def reserve():
    strict,_=data()
    blocked=set(P('round8/mining/excluded.txt').read_text().splitlines())
    assert len(blocked)==762 and len(strict)==120 and strict.system.nunique()==9
    h,d,c,sup=historic()
    w1=rd(W/'Резерв_01.csv',';');w2=rd(W/'w02/Резерв_02.csv',';')
    past=pd.concat([w1,w2],ignore_index=True)
    covered=set(past['Состав, ат.%'])|set(rd(R/'Резерв.csv',';')['Состав, ат.%'])
    entries=[]
    for b in ('light','transition'):
        for r in rd(D/b/'reserve.csv').to_dict('records'):
            p=parse(r['formula']);system=r['system']
            assert len(p)==3 and min(p.values())>0 and abs(sum(p.values())-100)<1e-7
            assert system=='-'.join(sorted(p))
            assert system not in blocked|h|set(strict.system) and not any(set(p)<=v for v in sup)
            assert r['formula'] not in covered and key(normalize(p)) not in c|set(strict.duplicate_group)
            doi=r.get('related_doi') or (r['url'].split('doi.org/')[1] if 'doi.org/' in r['url'] else 'CN102115854A')
            assert doi.lower() not in d|set(strict.originating_doi)
            assert all(r[k] for k in ('url','note','locator'))
            prot=r.get('protocol') or ('Yuan2011_Cu_suction_XRD' if system=='Ag-Nb-Ni' else 'Jiang2023_rods_XRD')
            k=r['kind'];v=r['Dmm'].replace('.',',').replace('>=','≥')
            assert k in ('exact','bound','sample') and float(r['Dmm'].lstrip('<=>'))>0
            entries.append([system,r['formula'],v if k=='exact' else '',v if k=='bound' else '',v if k=='sample' else '',prot,r['url'],r['locator'],r['note'],r.get('earlier_proxy',''),r.get('related_doi','')])
    z=pd.DataFrame(entries,columns=w1.columns)
    assert len(z)==10 and z['Состав, ат.%'].is_unique
    assert z[z.iloc[:,2]!=''].iloc[0,1:3].tolist()==['Ni62.5Nb37.1875Ag0.3125','3']
    assert z.iloc[:,3].tolist().count('<3')==3 and z.iloc[:,3].tolist().count('≥10')==1
    assert sum(z.iloc[:,4]!='')==5
    for n,row in enumerate(z[z['Система']=='Ag-Nb-Ni'].itertuples(index=False,name=None)):
        sub=[.05,.15,.3,.50][n]
        assert parse(row[1])=={'Ni':62.5,'Nb':37.5-6.25*sub,'Ag':6.25*sub}
    output(D/'Резерв_03.csv',z)
    allr=pd.concat([past,z],ignore_index=True)
    assert allr.iloc[:,2:5].ne('').sum().tolist()==[9,11,8]
    assert (allr.iloc[:,2:5].ne('').sum(axis=1)==1).all()
    assert len({key(normalize(parse(u)))for u in allr['Состав, ат.%']})==len(allr)
    checks=[]
    for (s,series),v in allr.groupby(['Система','Серия']):
        x=v.loc[v.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).to_numpy()
        pairs=int((x[:,None]<x).sum())
        assert len(x)<5 or pairs<3
        checks.append([s,series,len(v),len(x),sum(v.iloc[:,3]!=''),sum(v.iloc[:,4]!=''),pairs,'нет'])
    screening=pd.DataFrame(checks,columns=rd(W/'Отбор_01.csv',';').columns)
    output(D/'Отбор_01–03.csv',screening)
    print('Reserve nights 1-3:',len(allr),'systems',allr['Система'].nunique(),'protocol rows',len(checks),'strict +0')
def phase():
    register()
    a=pd.read_csv(D/'yb_summary.csv')
    assert len(a)==48 and a.pair_disagreement.max()==a.Hit2.max()==a.exact_Hit2.max()==0
    b=pd.read_csv(D/'yb_centres.csv')
    assert len(b)==96 and b.balance.max()<1e-8 and b.max_error.max()<1e-9
    for e in ['Cu','Mg','Yb']:
        assert abs(.85*b['x'+e]+.15*b['p'+e]-b['h'+e]).max()<1e-8
    z=pd.read_csv(D/'yb_scores.csv')
    assert len(z)==48*28
    for r in a.itertuples(index=False):
        t=z[(z.branch==r.branch)&(z['mask']==r.mask)]
        assert t.id.nunique()==28
        y=t.Dmm.values;i,j=np.where(y[:,None]<y)
        assert len(i)==310
        for label,target in [('H',r.C_H),('H15',r.C),('direct',r.exact_C)]:
            p=t[label].to_numpy();dif=p[j]-p[i]
            assert abs((sum(dif>1e-9)+.5*sum(abs(dif)<=1e-9))/310-target)<1e-8
            assert sum(p>p[y==y.max()][0]+1e-9)>=2
        assert r.correct==(105 if r.branch=='partial' and r.mask&8 else 104) and r.ties==4
    for _,part in a.groupby('branch'):
        assert part.loc[part['mask']<8,'max_score_change'].max()<1e-7
    p=pd.read_csv(D/'phase/kappa_sites.csv').groupby('element').atoms_per_formula.sum()
    np.testing.assert_allclose(p.loc[['Cu','Mg','Yb']],[1.,3.966,9.034])
    assert set(rd(D/'phase/amendments.csv').formula)=={'YbCu4.25','YbCu4.4'}
    assert rd(D/'phase/replacement.csv').iloc[0][['formula','replace_formula']].tolist()==['YbCu6.5','Cu5Yb']
    print('48 variants, 96 centres, 14880 pairs per comparison, zero ranking discrepancies')
def main():
    if '--record' in sys.argv:assert not file.exists()
    lock();reserve();phase();verify()
    q=rd(Q/'Очередь_09.csv',';')
    assert len(q)>=44 and q.DOI.str.lower().is_unique
    for n,p in [(66,'lit/feng.json'),(67,'light/AIP.json')]:
        a=js(D/p)['message'];r=q.loc[q['№']==str(n)].iloc[0]
        assert a['DOI']==r.DOI and ' '.join(a['title'][0].split()) in r['Статья']
    for md in D.rglob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',md.read_text(encoding='utf-8-sig')):
            if link.startswith(('https:','http:')):continue
            path=md.parent/link.strip('<>').split('#')[0]
            if path==file and '--record' in sys.argv:continue
            assert path.is_file() and path.stat().st_size,(md,link)
    if '--record' in sys.argv:
        assert len(q)==44 and (q['Приоритет']=='Первая очередь').sum()==8
        files=[p for p in D.rglob('*') if p.is_file() and '__pycache__' not in p.parts]
        files+=[W/'queue_add/w03.csv',*[P('round8/light/gdfeal%d.jpg'%n) for n in (3,4,5,7)],P('round5/light/Sr_excluded.tsv')]
        for x in js(D/'lit/extraction.json')['documents']:files.append((D/'lit'/x['filename']).resolve().relative_to(P.cwd()))
        write(file,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=1,bounds=4,sample=5),new_full=0,new_binary=2,replacement=1,scenarios=48,doi_added=[66,67],doi_count=44,sha256={p.as_posix():sha(p)for p in sorted(set(files))}))
    hashes=js(file)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('OK w03, files',len(hashes))
if __name__=='__main__':main()
