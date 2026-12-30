"""Verify wave 02 and archive its evidence. Run from GFA_Benchmark, offline."""
from round8.strict import data,lock,historic,key,parse,normalize,sha,js,write,P
from datetime import datetime,timezone
from itertools import combinations
from math import comb
import pandas as pd,numpy as np
import sys,re
D=P('round9/w02');L=P('literature_request');J=D/'manifest.json'
def frame(name):
    return pd.read_csv(D/name,encoding='utf-8-sig',keep_default_na=False)
def main():
    lock()
    strict,_=data()
    assert len(strict)==120 and strict.system.nunique()==9 and strict.originating_doi.nunique()==7
    blocked=set(P('round8/mining/excluded.txt').read_text().splitlines())
    assert len(blocked)==762
    chem,doi,comp,sup=historic()
    x=frame('light/reserve.csv')
    assert len(x)==1 and frame('transition/reserve.csv').empty
    v=x.iloc[0];p=parse(v.formula);sig=key(normalize(p))
    assert v.kind=='exact' and v.Dmm==5 and v.formula=='Mg65Cu25Sm10'
    assert len(p)==3 and min(p.values())>0 and sum(p.values())==100
    assert v.system=='-'.join(sorted(p)) and v.system not in blocked|set(strict.system)
    assert v.system not in chem and not any(set(p)<=s for s in sup)
    assert sig not in comp|set(strict.duplicate_group)
    assert v.url.split('doi.org/')[1].lower() not in doi|set(strict.originating_doi)
    assert (D/'light'/v.asset).stat().st_size>0
    old=pd.read_csv('round9/Резерв_01.csv',sep=';',dtype=str,keep_default_na=False)
    for path in ('round9/Резерв_01.csv','round8/Резерв.csv'):
        z=pd.read_csv(path,sep=';')
        assert v.formula not in set(z['Состав, ат.%']) and v.system not in set(z['Система'])
    out=pd.DataFrame([[v.system,v.formula,v.Dmm,'','',v.protocol,v.url,v.locator,v.note,v.earlier_proxy,'']],columns=old.columns)
    if '--record' in sys.argv:
        assert not J.exists()
        out.to_csv(D/'Резерв_02.csv',index=False,sep=';',encoding='utf-8-sig')
    new=pd.read_csv(D/'Резерв_02.csv',sep=';',dtype=str,keep_default_na=False)
    assert new.equals(out.astype(str))
    a=pd.concat([old,new],ignore_index=True)
    assert len(a)==18 and not a.duplicated(['Состав, ат.%','Серия']).any()
    assert a['Численный Dmax, мм'].ne('').sum()==8
    assert a['Граница, мм'].ne('').sum()==7 and a['Только размер образца, мм'].ne('').sum()==3
    assert a[a['Численный Dmax, мм']!=''].groupby(['Система','Серия']).size().max()<5
    src=js(D/'acs/source.json')
    assert sha(src['file'])==src['hash'] and src['missing_dmax']==sum(src['n_elements'].values())==537
    b=frame('acs/ternaries.csv')
    assert b.status.value_counts().to_dict()==src['status'] and (len(b),sum(b.system.isin(blocked)))==(121,80)
    assert (b.system.isin(blocked)==b.status.eq('blocked')).all()
    assert len(frame('acs/D12W.csv'))==14 and sha('raw/rcoff/D12.zip')==js(D/'acs/D12W.json')['sha256']
    m=frame('transition/ribbon_crosswalk.csv')
    assert len(m)==140 and (m.average_distinct_proxy_labels==m.R21_Dmax).all()
    assert m[m.nominal_system==m.system].R21_Dmax.value_counts().to_dict()=={0:112,.1:8,.2:16}
    assert m[m.R21_Dmax==.1].gfa.map(lambda x:set(x.split('|'))=={'0','1'}).all()
    for k,v in js(D/'transition/input_hashes.json').items():assert sha(D/'transition'/k)==v
    for s in frame('light/sources.csv').itertuples():assert sha(D/'light'/s.name)==s.sha256
    q=pd.read_csv(L/'Очередь_09.csv',sep=';',dtype=str)
    w=q.loc[q['№'].astype(int)==65].iloc[0]
    cr=js(D/'light/Li2006.json')['message']
    assert cr['DOI']==w.DOI and cr['title'][0] in w['Статья'] and w['Ссылка']=='https://doi.org/'+w.DOI
    assert q.DOI.str.lower().is_unique and len(q)>=42
    sm=frame('ce_summary.csv');sc=frame('ce_scores.csv');cent=frame('ce_centres.csv')
    assert set(sm['mask'])=={0,1,2,3} and len(cent)==8 and len(sc)==32
    assert set(cent.status)=={'ok'} and cent.error.max()<1e-8
    assert not cent[['H_inside','H15_inside','product_inside']].any().any()
    for a in cent.itertuples():
        for el in ['Ce','Cu','Ga']:
            assert abs(getattr(a,'h'+el)-.85*getattr(a,'x'+el)-.15*getattr(a,'p'+el))<1e-8
    assert max(sm.score_delta)<1e-8 and max(sm['shift'])<1e-8
    tie=[]
    for id,g in sc.groupby('mask'):
        assert g.formula.nunique()==8 and (g.Dmm==10).sum()==3
        for label in ['H','H15']:
            y=g.Dmm.values;s=g[label].values
            comp=[np.sign((s[i]-s[j])*(y[i]-y[j])) if abs(s[i]-s[j])>1e-9 else 0 for i,j in combinations(range(len(s)),2) if y[i]!=y[j]]
            assert len(comp)==23
            correct,ties,wrong=[comp.count(k) for k in (1,0,-1)]
            C=(correct+.5*ties)/len(comp)
            eq=abs(s-s.max())<=1e-9
            options=list(combinations(y[eq],2))
            hit=sum(max(a)==y.max() for a in options)/len(options)
            r=sm[sm['mask']==id].iloc[0]
            assert abs(C-r['C_'+label])<1e-8 and abs(hit-r['Hit2_'+label])<1e-8
            tie.append([id,label,correct,ties,wrong,C,eq.sum(),sum(y[eq]==y.max()),hit,1-comb(5,2)/comb(8,2)])
    if '--record' in sys.argv:
        pd.DataFrame(tie,columns='mask criterion correct ties wrong C top_tied best_in_tie Hit2 random_Hit2'.split()).to_csv(D/'ce_rank.csv',encoding='utf-8-sig',index=False)
    np.testing.assert_allclose(frame('ce_rank.csv').iloc[:,2:].values,np.array([row[2:] for row in tie]))
    for md in D.rglob('*.md'):
        if md.name in ['document.md']:continue
        for link in re.findall(r'\]\(([^)]+)\)',md.read_text(encoding='utf-8-sig')):
            if link.startswith(('http:','https:')):continue
            f=md.parent/link.strip('<>').split('#')[0]
            if f==J and '--record' in sys.argv:continue
            assert f.is_file() and f.stat().st_size,(md,link)
    if '--record' in sys.argv:
        assert len(q)==42
        add=P('round9/queue_add/w02.csv')
        files=[p for p in D.rglob('*') if p.is_file() and '__pycache__' not in p.parts]+[add]
        write(J,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,reserve_added={'exact':1},full_sections_added=0,
           ce_scenarios=4,new_doi=[w.DOI],doi_count_at_close=len(q),sha256={f.as_posix():sha(f) for f in sorted(files)}))
    hashes=js(J)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('OK w02, hashes',len(hashes),'reserve +1, strict +0, phase +0, 4 Ce variants, 140 proxy checks, 537 omissions. DOI 65 verified.')
if __name__=='__main__':main()
