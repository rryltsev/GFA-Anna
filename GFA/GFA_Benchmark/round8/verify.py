"""Local audit of the numerical dataset, held-out predictions and H15 scenarios."""
from round8.strict import *
from round8.phase_test import phase_lock
from round8.numeric import full
from pathlib import Path
import sklearn,scipy

L=Path('literature_request')
def csv8(f):
    return pd.read_csv(R/(f+'.csv'),float_precision='round_trip')
def rus8(f):
    return pd.read_csv(R/(f+'.csv'),sep=';',decimal=',',encoding='utf-8-sig')
def close(a,b):
    np.testing.assert_allclose(a,b,atol=1e-9,rtol=1e-8,equal_nan=True)
def audit():
    assert __debug__
    lock()
    phase_lock()
    old={}
    for name in ['run_manifest.json','extension_manifest.json',*[f'round{i}/manifest.json' for i in range(3,8)]]:
        h=js(name)['sha256']
        for k,v in h.items():assert sha(k)==v,k
        old[name]=len(h)
    for k,v in js(R/'light/independent/input_hashes.json').items():assert sha(k)==v,k
    u,t=data()
    assert len(u)==120 and u.system.nunique()==9 and u.originating_doi.nunique()==7
    assert not u.previous_RF_superset.any() and not u.open_low.any() and not u.open_high.any()
    assert len(t)==15 and (t.iloc[:,2]>=5).sum()==14
    nh=t[(t.iloc[:,2]>=5)&(t.iloc[:,4]>=3)]
    assert len(nh)==13 and tuple(nh.iloc[:,[2,4]].sum())==(152,700)
    assert t.fillna('').astype(str).iloc[:,[0,1,2,3,4,5,7,8,9]].values.tolist()==rus8('Отбор').fillna('').astype(str).iloc[:,[0,1,2,3,4,5,7,8,9]].values.tolist()
    u=u.set_index('obs_id')
    wide=rus8('Численные_14').set_index('obs_id')
    wref=full().set_index('obs_id')
    assert wide.index.equals(wref.index) and wide.index.is_unique and wide['Система'].nunique()==14
    close(wide['Численный Dmax, мм'],wref['Численный Dmax, мм'])
    assert set(wide.index[wide['В строгой выборке']=='да'])==set(u.index)
    assert set(wide.loc[wide['Для сравнения по прежней новизне']=='да','Система'])==set(nh['Система'])
    exported=rus8('Dmax_строго').set_index('obs_id')
    d=csv8('observations').set_index('obs_id')
    p=csv8('predictions').set_index('obs_id')
    indep=csv8('light/independent/strict120').set_index('obs_id')
    for g in [d,p,indep,exported]:
        assert g.index.is_unique and set(u.index)==set(g.index)
    for g in [d,p,indep]:
        for k in ['system','formula']:assert (g.loc[u.index,k].values==u[k].values).all()
    x=exported.loc[u.index]
    assert (x['Система']==u.system).all() and (x['Состав, ат.%']==u.formula).all()
    assert x['Источник'].str.startswith('https://').all() and x['Локатор'].notna().all()
    for col in ['Dmax, мм','Численный Dmax, мм','Нижняя граница, мм','Верхняя граница, мм']:close(x[col],u.low)
    for v in [d.loc[u.index].low,d.loc[u.index].high,p.loc[u.index].low,indep.loc[u.index].Dmm]:close(v,u.low)
    for k in ['Tg','Tx','Tm','Tl']:close(x[k+', К'],u[k]+273.15*(u.temperature_unit=='C'))
    ph={'h15_core':'H15','structural_core':'H15_structural','partial_core':'H15_partial'}
    for k,col in {'W':'W','negP':'−P','H':'H','RF':'RF log10(мм)','h15_core':'H15 сечения',
                   'structural_core':'H15 структуры','partial_core':'H15 частичные'}.items():
        close(x[col],p.loc[u.index,k])
        if k!='RF':close(indep.loc[u.index,ph.get(k,k)],p.loc[u.index,k])
    rf=csv8('test_rf')
    ff=js(R/'folds.json')
    assert len(ff)==27 and len(rf)==360 and (rf.groupby('obs_id').seed.nunique()==3).all()
    for f in ff:
        tr=u.loc[f['train']];te=u.loc[f['test']]
        assert te.system.nunique()==1 and tr.index.is_unique and te.index.is_unique
        assert set(te.index)==set(u.index[u.system==te.system.iloc[0]])
        assert set(tr.index)==set(u.index[~u.system.isin(te.system)&~u.originating_doi.isin(te.originating_doi)])
        assert set(rf.loc[(rf.seed==f['seed'])&(rf.fold==f['fold']),'obs_id'])==set(te.index)
    close(rf.groupby('obs_id').pred.mean().loc[p.index],p.RF)
    z=csv8('series')
    independent=csv8('light/independent/systems').set_index('system')
    totals=csv8('summary').set_index('method')
    pairs8=csv8('allpairs')
    assert not pairs8.duplicated(['method','lower','higher']).any()
    assert (u.loc[pairs8.lower].low.values<u.loc[pairs8.higher].low.values).all()
    for name,g in z.groupby('method'):
        w=g.set_index('system').sort_index()
        assert w.index.is_unique
        assert (w.n>=5).all() and (w.pairs>=3).all()
        close(w[['C','hit2']].mean(),totals.loc[name,['C','hit2']])
        group=pairs8[pairs8.method==name].groupby('system')
        close(group.correct.mean(),w.C);close(group.size(),w.pairs)
        if name not in ['W','H','negP',*ph]:continue
        key=ph.get(name,name)
        ind=independent.dropna(subset=['C_'+key]).sort_index()
        assert ind.index.equals(w.index)
        close(ind[['n','pairs','C_'+key,'Hit2_'+key]],w[['n','pairs','C','hit2']])
    assert list(totals.loc[['h15_core','partial_core','structural_core'],'systems'])==[1,2,7]
    assert list(totals.loc['W',['n','pairs']])==[120,641]
    brief=rus8('Системы').set_index('Система')
    assert brief.index.is_unique and set(brief.index)==set(u.system)
    for k,col in {'W':'C W','H':'C H','negP':'C −P','RF':'C RF','h15_core':'C H15 сечения',
                   'structural_core':'C H15 структуры','partial_core':'C H15 частичные'}.items():
        close(brief[col],z[z.method==k].set_index('system').C.reindex(brief.index))
    am=csv8('phase_search/amendments')
    assert (len(am),am.formula.nunique(),am.system.nunique())==(9,7,4)
    cen=csv8('phase_centres')
    xyz=['x1','x2','x3']
    close(.85*cen[xyz].values+.15*cen[['p1','p2','p3']].values,cen[['h1','h2','h3']].values)
    pts=csv8('phase_points')
    close(pts[xyz].sum(axis=1),1.)
    assert not pts.duplicated(['branch','system','formula']).any()
    scores=csv8('phase_scores')
    effects=csv8('phase_effects')
    by=['branch','system','scenario']
    assert len(effects)==18 and not effects.duplicated(by).any() and len(scores)==effects.n.sum()
    for r in effects.itertuples():
        choose=lambda g:g[(g.branch==r.branch)&(g.system==r.system)&(g.scenario==r.scenario)]
        a=choose(scores);c=choose(cen)
        b=u.loc[a.obs_id]
        assert len(b)==r.n and set(b.index)==set(u.index[u.system==r.system])
        centres=c.loc[c.status=='ok',xyz].values
        close(-50*abs(b[xyz].values[:,None,:]-centres).sum(2).min(1),a.updated)
        close(a.old,p.loc[a.obs_id,r.branch+'_core'])
        y=b.low.values;i,j=np.where(y[:,None]<y)
        assert len(i)==r.pairs
        for v,C,hit in [(a.old.values,r.H15_old,r.Hit2_old),(a.updated.values,r.H15_new,r.Hit2_new)]:
            close(win(v,i,j)/len(i),C);close(top(v,2,y==y.max()),hit)
    combined=effects[effects.scenario=='combined']
    assert set(combined.loc[combined.change_pp.abs()>1e-8,'system'])=={'Cu-Mg-Yb'}
    assert len(rus8('H15_изменения'))==len(combined)==5
    close(combined.Hit2_new,combined.Hit2_old)
    rs=rus8('Резерв')
    assert rs.iloc[:,2:5].count().tolist()==[7,9,13] and (rs.iloc[:,2:5].count(axis=1)==1).all()
    assert set(rs.iloc[:,0]).isdisjoint(set(u.system))
    lead=csv8('mining/DPN_summary')
    assert len(lead)==52 and lead['size'].sum()==207 and lead[~lead.blocked]['size'].max()==1
    for k,h in js(R/'mining/screen.json')['downloads'].items():assert sha(R/'mining'/k)==h,k
    q=rus8('../literature_request/Очередь_08')
    assert len(q)==q.DOI.str.lower().nunique()==32
    new=q[q['Добавлена']=='да']
    assert new['Ветка'].value_counts().to_dict()=={'Dmax':4,'H15':5}
    def lines(n):return (L/(n+'_08.txt')).read_text(encoding='utf-8-sig').splitlines()
    assert q.DOI.tolist()==lines('Все_DOI') and set(new.DOI)==set(lines('Новые_DOI'))
    assert q.DOI.tolist()[:7]==lines('Приоритет_DOI')
    assert set(q.DOI)-set(new.DOI)==set((prev/'DOI_remaining.txt').read_text(encoding='utf-8-sig').splitlines())
    print('OK | Previous files',sum(old.values()),'| 9 systems, 7 sources, 120 rows, 641 pairs | 27 RF fits | 18 H15 scenarios | 32 DOI')
    return old

def main():
    previous=audit()
    dst=R/'manifest.json'
    if '--record' in sys.argv:
        assert not dst.exists()
        files=[k for k in R.rglob('*') if k.is_file() and '__pycache__' not in k.parts and k!=dst]+list(L.glob('*_08.*'))
        assert len(list(L.glob('*_08.*')))==5
        write(dst,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),local=True,
            software=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,sklearn=sklearn.__version__,scipy=scipy.__version__),
            previous=previous,target=dict(goal=15,systems=9,increment=0,needed=6,sources=7,rows=120,pairs=641),
            secondary=dict(structures=7,full_sections_added=0,phase_scenarios=18,doi_added=9),
            sha256={k.as_posix():sha(k) for k in sorted(files)}))
    if '--preflight' not in sys.argv:
        hashes=js(dst)['sha256']
        for k,v in hashes.items():assert sha(k)==v,k
        print('Manifest OK',len(hashes))
if __name__=='__main__':main()
