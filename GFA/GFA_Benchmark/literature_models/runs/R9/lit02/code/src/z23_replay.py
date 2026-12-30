"""Re-run the nested model and expose its three input predictions for the grids."""
from dataio import *
sys.path.insert(0,str(L/'assets/xlit'))
import z23,argparse
from predict import grid
from threadpoolctl import threadpool_limits
def surface(name,base,stack,grids,out,test,reference):
    idx=[ELEMENTS.index(q)for q in name.split('-')]
    def evaluate(x):
        a=np.zeros((len(stack),len(x),3))
        for i,(knn,boosters,nets) in enumerate(base):
            near=knn.predict(x)
            boost=[f.predict(x)for f in boosters]
            for j,(weights,meta) in enumerate(stack):
                a[j,:,0]+=weights[i,0]*near
                a[j,:,1]+=weights[i,1]*boost[j%len(boost)].astype(float)
                a[j,:,2]+=weights[i,2]*z23.forward(x,nets[j])
        return np.c_[a.mean(0),np.mean([meta.predict(a[j])for j,(_,meta)in enumerate(stack)],axis=0)]
    with threadpool_limits(1):
        np.testing.assert_allclose(evaluate(test)[:,3],reference,rtol=1e-12,atol=1e-12)
        for n in grids:
            coords=grid(n);result=np.empty((len(coords),4))
            for i in range(0,len(coords),4096):
                x=coords[i:i+4096];a=np.zeros((len(x),len(ELEMENTS)));a[:,idx]=x
                result[i:i+len(x)]=evaluate(a)
            assert np.isfinite(result).all()
            np.savez_compressed(out/'maps'/f'{name}_{n}.npz',**dict(zip(['Z23_KNN','Z23_XGB','Z23_DNN','Z23_stack'],result.T)))
    print('Z23',name,flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=P);ap.add_argument('--out',type=P);ap.add_argument('--maps',action='store_true')
    a=ap.parse_args();c=js(a.base/'config.json')
    z23.surface=surface
    z23.run(c,a.out,a.maps)
    for f in ('z23_seed','z23_oof','z23_predictions'):
        pd.testing.assert_frame_equal(read(a.base/(f+'.csv')),read(a.out/(f+'.csv')),rtol=1e-11,atol=1e-11)
    rows=[]
    for path in (a.out/'maps').glob('*.npz'):
        with np.load(path)as x,np.load(a.base/'maps'/('Z23_'+path.name))as y:
            m=np.max(abs(x['Z23_stack']-y['Z23_stack']));assert m<1e-10
            rows.append(dict(file=path.name,max_abs=m,n=len(x['Z23_stack'])))
    write(a.out/'replay.csv',rows)
    print('Stack replay validated',len(rows),flush=True)
