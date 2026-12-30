"""Тесты арифметики и исходных таблиц. Это не итоговая оценка качества."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import argparse
import csv
import numpy as np
import bench as b
import model


def read(name):
    with (b.DATA/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def point(row):
    c=np.array([float(row[k]) for k in ('Zr','M_at','Al')])
    assert c.sum()==100 and min(c)>0
    return c


def check_sources():
    x=read('compositions.csv')
    y=read('observations.csv')
    centers=read('published.csv')
    assert len(centers)==36 and len(x)==len(y)==45
    assert len(set(r['id'] for r in x))==45
    assert set(r['id'] for r in x)==set(r['id'] for r in y)
    assert sum(r['relation']=='lt' for r in y)==10
    obs={r['id']:r for r in y}
    assert all(obs[r['id']]['relation'] in ('lt','eq') for r in x)
    best={}
    for m,n in zip(('Ni','Co','Cu'),(36,8,1)):
        xx=[r for r in x if r['M']==m]
        assert len(xx)==n and len(set(tuple(point(r)) for r in xx))==n
        d=np.array([float(obs[r['id']]['mm']) for r in xx])
        assert all(obs[r['id']]['relation']=='eq' for r,v in zip(xx,d) if v==max(d))
        best[m]=np.array([point(r) for r,v in zip(xx,d) if v==max(d)])
    for method,expected in [('Gallego',[3,0,9]),('Toop',[5,3,8])]:
        result=[]
        for m in best:
            z=sorted([r for r in centers if r['M']==m and r['method']==method],key=lambda r:float(r['PHSS']))
            assert [int(r['rank']) for r in z]==list(range(1,7))
            result.append(float(min(b.distance(point(z[1]),best[m]))))
        assert result==expected
        print(method,'distances in at.% (Ni, Co, Cu)',result)


def check_models():
    q=b.maps(('Pd','Ni','P'),[40,40,20])['Rc'][0]
    assert abs(q-7.11624939)<1.e-6
    print('Pd40Ni40P20 Rc =',q,'K/s')
    g=b.grid()
    assert len(g)==4851 and len(b.grid(200))==19701
    for e in b.SYSTEMS+(b.TRANSFER,):
        for table in ['Gabski','Takeuchi']:
            kw=b.regular_kwargs(e,table)
            scores=b.maps(e,g,table)
            for v in scores.values():
                assert np.isfinite(v).all()
            np.testing.assert_allclose(model.phss(g/100,**kw),scores['P_HSS'],atol=1.e-10)
    z=b.candidates()
    assert len(z)==6 and sorted(r['family'] for r in z)==[1,1,2,2,3,3]
    np.testing.assert_allclose(z[1]['at'],[55.085,30.280,14.634],atol=.001)
    print('Shindo / Zr-Ni-Al, rank 2',np.round(z[1]['at'],4))


def main():
    ap=argparse.ArgumentParser()
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--mdf',help='local parquet file')
    group.add_argument('--download',action='store_true',help='download the pinned version of MDF')
    args=ap.parse_args()
    check_sources()
    check_models()
    if args.mdf or args.download:
        import forest
        raw=forest.get_data(args.mdf)
        fit=forest.train(raw)
        print(fit[2])
        assert fit[2]['after_dedup']==825
        assert forest.train_frame(raw,True)[2]['after_dedup']==686
        for el in b.SYSTEMS:
            assert np.isfinite(forest.predict(fit,el,b.grid()[::100])).all()
        print('Random forest OK')
    print('OK')


if __name__=='__main__':
    main()
