"""Offline stage 13 validation. No network access. Only --draft and --record write."""
from round9.w13.common import *
from round9.w13 import design,additional,rf,physical,stats,phase,envelope,diagnostics,crystal,index,bibliography,figures
from round8.strict import historic
from datetime import datetime,timezone
from urllib.parse import unquote
import subprocess,re
A=D/'maps';I=D/'independent';L=D/'series';Q=P('literature_request')
manifest=D/'manifest.json';record='--record'in sys.argv;draft='--draft'in sys.argv
oldfiles=[W/'Резерв_01.csv']+[W/f'w{k:02}/Резерв_{k:02}.csv'for k in range(2,13)]
def rd(path,sep=','):
    return pd.read_csv(path,sep=sep,dtype=str,keep_default_na=False,encoding='utf-8-sig')
def export(name,rows,prototype):
    z=pd.DataFrame(rows,columns=rd(prototype,';').columns)
    if (record or draft)and not(D/name).exists():z.to_csv(D/name,sep=';',encoding='utf-8-sig',index=False)
    pd.testing.assert_frame_equal(rd(D/name,';'),z.astype(str))
    return z
def standard(v):return key(normalize(parse(v)))
def reserve():
    strict=fixed()
    block=set((R/'mining/excluded.txt').read_text().splitlines())
    h,d,c,sup=historic()
    assert len(block)==762
    old=[rd(p,';')for p in oldfiles];archive=rd(R/'Резерв.csv',';')
    seen={standard(s)for s in pd.concat([archive,*old])['Состав, ат.%']}
    assert len(seen)==107
    earlier={k.lower()for k in d|set(strict.originating_doi)}
    assert not earlier&{'10.1016/s1359-6462(00)00652-7','10.1088/1742-6596/144/1/012103'}
    avoid=block|h|set(strict.system)|{'B-Co-Ta','Cu-Ga-La','Ag-P-Pt'}
    rows=[]
    for folder in [I,L]:
        for v in rd(folder/'reserve.csv').itertuples(index=False):
            p=parse(v.formula);s=v.system
            assert abs(sum(p.values())-100)<1e-8 and len(p)==3 and min(p.values())>0 and s=='-'.join(sorted(p))
            assert s not in avoid and not any(set(p)<=a for a in sup)
            assert standard(v.formula)not in c|seen|set(strict.duplicate_group)
            seen.add(standard(v.formula))
            assert v.protocol and v.note and v.url.startswith('https://') and (folder/v.asset).stat().st_size>900
            assert v.kind=='bound' and s in ['Al-Fe-Sm','Fe-Ga-Nd']
            if s=='Al-Fe-Sm':
                assert v.formula=='Sm60Fe30Al10'and v.Dmm=='<1'and 'Kong_gr1.gif'==v.asset
            else:
                assert v.formula in ['Nd76Ga4Fe20','Nd72Ga8Fe20','Nd68Ga12Fe20']and v.Dmm=='<3'and v.asset=='stoica_5.png'
                a=p['Ga']/.8
                assert a in [5,10,15] and abs(p['Nd']-(100-a)*.8)<1.e-10 and p['Fe']==20
            rows.append([s,v.formula,'',v.Dmm,'',v.protocol,v.url,v.locator,v.note,v.earlier_proxy,''])
    for f,n,d0 in [('repeats.csv','Nd60Fe30Ga10','<1'),('Kumar_repeat.csv','Nd60Co30Al10','>=3')]:
        t=rd(I/f);assert len(t)==1 and t.formula.iloc[0]==n and t.Dmm.iloc[0]==d0
        a0=pd.concat(old);previous=a0.loc[a0['Состав, ат.%'].map(standard)==standard(n)]
        assert len(previous)==1 and t.protocol.iloc[0]not in set(previous['Серия'])
    assert len(rows)==4
    z=export('Резерв_13.csv',rows,W/'Резерв_01.csv')
    u=pd.concat(old+[z],ignore_index=True)
    assert len(u)==len(set(standard(s)for s in u['Состав, ат.%']))==82
    assert u.iloc[:,2:5].ne('').sum().tolist()==[13,35,34] and u['Система'].nunique()==42
    assert (u.iloc[:,2:5].ne('').sum(1)==1).all()
    tests=[]
    for (s,p),a in u.groupby(['Система','Серия']):
        x=a.loc[a.iloc[:,2]!=''].iloc[:,2].str.replace(',','.',regex=False).astype(float).values
        n=int(np.sum(x[:,None]<x))
        assert len(x)<5 or n<3
        tests.append([s,p,len(a),len(x),sum(a.iloc[:,3]!=''),sum(a.iloc[:,4]!=''),n,'нет'])
    assert len(tests)==53
    export('Отбор_01–13.csv',tests,W/'Отбор_01.csv')
    assert len(seen)==111
    print('Reserve 82 compositions across 42 systems, 53 protocols. Numeric/bound/size 13/35/34, eligible 0')
def files():
    for r in rd(A/'manifest.csv').itertuples():
        assert sha(A/r.file)==r.sha256 and (A/r.file).stat().st_size==int(r.bytes),r.file
    for r in rd(A/'cif_summary.csv').itertuples():assert sha(A/(r.COD+'.cif'))==r.sha256
    assert len(rd(A/'cif_summary.csv'))==26 and len(rd(A/'bounds_audit.csv'))==8
    assert sha(A/'manifest.csv')=='5b8b93c851445ef273fdf4ff6b294b96031ca75645f3ae65fd886992724cd978'
    assert len(rd(A/'manifest.csv'))==311 and len(js(L/'locked.json'))==199
    aux=table(A/'witnesses.csv')
    assert len(aux)==104 and (aux.comparisons==82).all()
    x=aux[['z_B','z_Co','z_W']].values
    p=aux[['p_B','p_Co','p_W']].values
    u=get('fixed_centres').query("system=='B-Co-W' and model=='H' and centre==1")[['x1','x2','x3']].values
    assert abs(.85*x+.15*p-u).max()<1.e-12
    v=get('envelope').set_index('set')
    for k,t in aux.groupby('set'):
        np.testing.assert_allclose([t.C.min(),t.C.max(),t.Hit2.min(),t.Hit2.max()],v.loc[k,['Cmin','Cmax','hit_min','hit_max']].astype(float),atol=1.e-14,rtol=0)
    for nm,v in js(L/'locked.json').items():assert sha(L/nm)==v,nm
    assert len(rd(L/'network.csv'))==3132 and len(rd(L/'queries.csv'))==163
    assert len(rd(L/'status.csv'))==40 and len(rd(L/'xrd.csv'))==184
    v=js(I/'check.json');assert v['pair_rows']==5417 and v['system_rows']==66 and v['top2_sets']==215
    assert v['all_pair_credits_match'] and v['all_leaders_and_boundaries_match']
    assert len(js(D/'supp/web.json'))==9
    src=js(D/'pdf_list.json')
    assert len(src)==647
    records=pd.concat([rd(D/'pdf_unique.csv'),rd(D/'pdf_duplicates.csv')],ignore_index=True)
    assert len(records)==len(src) and sorted(records.file)==src
    assert (rd(D/'pdf_unique.csv').status=='indexed').sum()==580
    for r in records.itertuples():assert sha(r.file)==r.sha256,r.file
    assert len(get('pdf_index').query('n>=5'))==16
    assert get('ref_matches').relevant.value_counts().to_dict()=={'yes':217,'unmatched':55,'no':46}
    assert get('rf_audit').shape[0]==216 and len(get('rf_raw'))==2874
    assert len(get('paired_phases'))==30 and len(get('phase_balance'))==60 and len(get('phase_sites'))==555
    assert len(get('states'))==46 and len(get('masks'))==32768
    assert get('masks').in_core_only.sum()==4096 and get('masks').hit2.max()==0
    assert len(get('alternatives'))==24 and np.allclose(get('alternatives').C,38/82)
    assert len(get('crystal_pairs'))==51
    assert get('crystal_pairs').query("system=='Cu-Mg-Yb'").changed_pairs.max()==0
    assert get('crystal_pairs').query("mode=='omit'").changed_pairs.iloc[0]==8
    assert len(get('changed_pairs'))==3
def queue():
    q=rd(Q/'Очередь_09.csv',';')
    assert q.DOI.str.lower().is_unique
    new=rd(W/'queue_add/w13.csv',';')
    assert len(new)==4
    for i,(v,k)in enumerate(zip(new.itertuples(),['has','jed','kong','kasz'])):
        m=js(D/f'supp/{k}.json')['message']
        assert m['DOI'].lower()==v.DOI.lower()and m['author'][0]['family'].lower()in v.Статья.lower()and int(v[1])==104+i
        assert unquote(v.Ссылка)=='https://doi.org/'+v.DOI
        assert str(m['volume'])in v.Статья and m['page'].replace('-','–')in v.Статья
    assert set(rd(I/'queue.csv').DOI)==set(new.DOI.iloc[2:])
    if record or draft:
        assert not(q['№']=='28').any()and len(q)==83
        assert (q['Приоритет']=='Первая очередь').sum()==10 and (q['Добавлена']=='да').sum()==52
        assert set(new.DOI)<=set(q.DOI)
        for title,extract in [('Все',q),('Новые',q[q['Добавлена']=='да']),('Приоритет',q[q['Приоритет']=='Первая очередь'])]:
            assert set((Q/(title+'_DOI_09.txt')).read_text(encoding='utf-8-sig').splitlines())==set(extract.DOI)
        for text in ['1511056','1511587','b3549343','b3549337']:
            assert text in (Q/'Очередь_09.md').read_text(encoding='utf-8')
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
    reserve();q=queue()
    if draft:return
    files();links()
    sys.argv=sys.argv[:1]
    subprocess.run([sys.executable,'-B',str(I/'verify.py')],check=True)
    rf.run();physical.main();stats.main();phase.main();envelope.main();diagnostics.main();crystal.main();index.evaluate();bibliography.evaluate();figures.main()
    if record:
        paths=[p for p in D.rglob('*')if p.is_file()and '__pycache__'not in p.parts]
        paths+=[W/'queue_add/w13.csv',R/'Резерв.csv',R/'mining/excluded.txt']+oldfiles+[U/'Отбор_01–12.csv',U/'manifest.json',W/'w10/supp/literature.csv',W/'w11/abstracts.csv',U/'alloys/network.csv',W/'w11/abstracts.py',U/'normalize.py',U/'freeze.py']+physical.extra_inputs
        for nm in ['protocol','additional','structural']:paths+=list(map(P,js(D/(nm+'.json'))['sha256']))
        for mode in ['h15','structural','partial']:
            v=js(prev/mode/'inputs.json')
            paths.extend([P(v['source']),P(v['eligibility'])])
        write(manifest,dict(utc=datetime.now(timezone.utc).isoformat(),strict_added=0,new_reserve=dict(exact=0,bounds=4,sample=0),new_full_strict=0,strict_systems=9,phase_primary=[S],replays=dict(chemistries=9,sources=7,rods=120,pairs=641,forests=216,phase_subsets=32768),doi_added=list(range(104,108)),doi_count=len(q),sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
    hashes=js(manifest)['sha256']
    for p,v in hashes.items():assert sha(p)==v,p
    print('w13 OK, SHA-256 files',len(hashes))
if __name__=='__main__':main()
