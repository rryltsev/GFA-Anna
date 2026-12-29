"""Local rebuild from the unchanged LIT01 project. Run from GFA_Benchmark."""
import argparse
from dataio import P, js, read, write, pd, np, rfX, base, distances, XYZ

def build(src,out):
    lab=read(src/'labels.csv')
    ext=read(src/'training_blocked.csv')
    data=pd.concat([lab,ext],ignore_index=True)
    assert data.obs_id.is_unique
    geo=js(src/'centres.json')
    ranks=[]
    for system in sorted(set(lab.system)):
        rank=np.argsort(np.argsort(geo[system]['radii']))
        ranks.append(dict(system=system,**{f'rank{i+1}':r for i,r in enumerate(rank)}))
    write(out/'ranks.csv',ranks)
    ref=read(src/'distances.csv').set_index('obs_id')
    def compute(d):
        rows=[]
        for system,g in d[['obs_id','system',*XYZ]].groupby('system'):
            x=g[XYZ].values
            m=geo[system]
            a=base(x,m)
            z=rfX(tuple(system.split('-')),x)
            assert z.shape[1]==256
            u=pd.DataFrame(z,columns=[f'f{i}' for i in range(256)],index=g.obs_id)
            u['B']=a['B_delta_Hmix']
            u['negP']=a['negP']
            for k in ('H','W','fixed'):
                cols=[f'd{k}{i}' for i in (1,2,3)]
                vals=distances(x,m,k)
                np.testing.assert_allclose(vals,ref.loc[g.obs_id,cols],rtol=0,atol=1e-12)
                if k=='H':np.testing.assert_allclose(-vals[:,2],a['H'],rtol=0,atol=1e-12)
                u[cols]=vals
            rows.append(u)
        return pd.concat(rows).loc[data.obs_id]
    mat=compute(data)
    pd.testing.assert_frame_equal(mat,compute(data.iloc[::-1]),check_exact=False,atol=1e-12,rtol=0)
    assert np.isfinite(mat.values).all()
    for name,d in [('design',lab),('external',ext)]:
        write(out/(name+'.csv'),mat.loc[d.obs_id].reset_index())
    print(mat.shape,'all descriptors finite, distances and order verified')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',type=P)
    p.add_argument('output',type=P)
    a=p.parse_args()
    build(a.source,a.output)
