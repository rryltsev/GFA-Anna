"""Проверки сохранённых результатов. Повторный подбор моделей не выполняется."""
from common import (BASE, RUNS, ELEMENTS, ZR, XYZ, read, read_json, digest, np, pd, dist, opt)
import os, runpy, io, contextlib, sys
from statistics import mean
from math import comb

def validate():
    os.chdir(BASE)
    inputs=read_json('protocol.json')['inputs_sha256']
    for f,h in inputs.items():
        assert digest(f)==h,f
    data=read('data_audit.csv')
    t=read('metrics.csv')
    a=t.query("task=='A'")
    b=t.query("task=='B'")
    assert not (b.system=='Cu').any() and not (b.series=='Wada2009').any()
    assert not a.model.isin(['Medoid','Table_PHSS','Table_Hmix']).any()
    assert len(data)==57 and data.id.is_unique
    q=read('predictions.csv')
    sc=read('scores.csv')
    assert sc.cost.notna().all()
    assert q.status.eq('ok').all()
    assert not q.query("system=='Mg'").model.str.startswith(('Gallego','Toop')).any()
    r=read('roots.csv')
    assert r.success.all() and r.valid.sum()==108
    assert (r[r.valid].groupby(['system','table','starts','family']).size()==2).all()
    v=r[r.valid]
    assert v.matched_valid.all() and v.stable_sign.all() and v.bench_candidate_10.all()
    assert (v[['residual','residual_abs']]<=1e-6).all().all()
    assert (v[['curvature_i','curvature_j','curvature_i_half','curvature_j_half']]>0).all().all()
    with np.load('maps.npz') as maps:
        for run,(_,n,strict) in RUNS.items():
            grid=maps['grid_'+str(n)]
            assert len(grid)==(n-1)*(n-2)//2 and (grid>0).all() and (grid.sum(axis=1)==100).all()
            for s in ELEMENTS:
                pts=q[(q.run==run)&(q.system==s)]
                assert np.allclose(pts.groupby('model').weight.sum(),1)
                for name in ('H','P_HS','P_HSS','Rc','RF'):
                    field=maps[f'{run}_{s}_{name}']
                    assert np.isfinite(field).all()
                    j=opt(-field if name=='RF' else field)
                    centers=pts[pts.model==name]
                    np.testing.assert_allclose(centers[XYZ].values,grid[j])
                    np.testing.assert_allclose(centers.value,field[j])
                    if run=='fine':
                        z=maps['grid_100']
                        keep=(grid==np.floor(grid)).all(axis=1)
                        np.testing.assert_array_equal(grid[keep],z)
                        np.testing.assert_allclose(field[keep],maps[f'base_{s}_{name}'],atol=1e-10)
                    if run=='takeuchi' and name=='RF' or strict and name!='RF':
                        np.testing.assert_array_equal(field,maps[f'base_{s}_{name}'])
                for row in pts[pts.kind=='theta'].itertuples():
                    z=np.array([row.a,row.b,row.c])
                    assert np.isclose(dist(z,grid).min(),row.shift)
    # Отдельная реализация через csv, Fraction и максимум разностей по компонентам.
    assert len(sys.argv)==1
    with contextlib.redirect_stdout(io.StringIO()):
        u=runpy.run_path(str(BASE/'independent.py'))
    for row in a.itertuples():
        if row.series=='Wada2009' and row.model=='Random':
            continue
        target='Wada' if row.series=='Wada2009' else row.system
        key=row.run,row.model,target
        assert np.isclose(row.d,u['means'][key],rtol=0,atol=1e-9),key
        if row.model!='Random':
            assert abs(row.d_raw-mean(u['raw'][key]))<1e-9,key
    linf=u['d']
    for row in b.itertuples():
        s,m,k=row.system,row.model,int(row.k)
        key=row.run,m,s
        local=u['cand'][s]
        if m.startswith('Table_'):
            costs=[{j:float(u['tab'][j][m[6:]]) for j in local}]
        elif m=='Random':
            costs=[{j:0 for j in local}]
        elif row.rule=='direct' and m in ['RF','H','P_HS','P_HSS','Rc']:
            costs=[u['scores'][key]]
        else:
            costs=[{j:linf(x,z) for j,x in local.items()} for z in u['centers'][key]]
        assert len(costs)==row.n_centers
        expected=list(map(float,map(mean,zip(*(u['assess'](s,c,k) for c in costs)))))
        np.testing.assert_allclose(expected,[row.Hit,row.loss_lower,row.loss_upper],rtol=0,atol=1e-9)
        assert abs(row.D_lower+row.loss_upper-row.D_star)<1e-9
        assert abs(row.D_upper+row.loss_lower-row.D_star)<1e-9
    selections=read('selections.csv')
    group=selections.groupby(['run','system','model','rule','k'])
    assert np.allclose(group.probability.sum(),1)
    for row in selections.itertuples():
        assert len(set(row.ids.split()))==row.k
    assert (read('rank_draws.csv').groupby('method').size()==216).all()
    print(f'OK. {len(a)} location and {len(b)} selection rows. All maps, 108 valid roots, exclusions, intervals, ties and independent evaluation passed.')
if __name__=='__main__':
    validate()
