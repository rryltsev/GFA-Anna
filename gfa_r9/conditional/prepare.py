"""Local R9 feature rebuild. Only the composed R9 descriptors go into the public replay."""
from dataio import L,P,read,pd,np,XYZ,heats
from xlit import features
import argparse

def extract(d):
    rows=[]
    for s,g in d[['obs_id','system',*XYZ]].groupby('system'):
        vals=features(tuple(s.split('-')),g[XYZ].values,heats,only=['X21_C'])['X21_C']
        rows.append(pd.DataFrame(vals,index=g.obs_id,columns=['mean_Rm','spread_Eea','mean_Hf','entropy']))
    return pd.concat(rows).loc[d.obs_id]

def prepare(out):
    out.mkdir(exist_ok=True,parents=True)
    for source,dest in [('labels','design'),('training_blocked','external')]:
        d=read(L/'runs/R9/lit01'/(source+'.csv'))
        mat=extract(d)
        np.testing.assert_allclose(mat,extract(d.iloc[::-1]).loc[mat.index],rtol=1e-12,atol=1e-12)
        assert np.isfinite(mat.values).all()
        mat.to_csv(out/(dest+'.csv'),float_format='%.17g',lineterminator='\n',index_label='obs_id')
        print(dest,mat.shape,'order checked')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=P)
    prepare(ap.parse_args().out)
