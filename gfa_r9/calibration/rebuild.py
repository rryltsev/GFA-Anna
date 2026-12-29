"""Local reconstruction on the unmodified GFA_Benchmark snapshots. Aggregates only."""
from pathlib import Path
import csv,argparse,math
from lad import weights,certificate,solve,train_hash,controls
from dataio import L,XYZ,read,js,folds,np,pd
from predict import static
from criteria import scores

def run(root,out):
    if not __debug__:raise RuntimeError('Assertions required')
    o=L/'runs/R9/lit01'; w=L/'runs/R9/lit03'
    primary=read(o/'fits.csv').dropna(subset=['a','b'])
    phs=read(w/'methods/fields/fits.csv').rename(columns={'intercept':'a','slope':'b'})
    fits=pd.concat([primary,phs],ignore_index=True)
    ref=read(root/'all_rounds/predictions.csv').set_index(['variant','model_id','obs_id'])
    data=read(o/'labels.csv'); ext=read(o/'training_blocked.csv')
    geo=js(o/'centres.json')
    def fields(frame):
        groups=[]
        for s,g in frame[['obs_id','system',*XYZ]].groupby('system'):
            e=s.split('-'); x=g[XYZ].values
            groups.append(pd.DataFrame({**static(tuple(e),x,geo[s]),**scores(e,x)},index=g.obs_id))
        return pd.concat(groups)
    combined=pd.concat([data,ext],ignore_index=True)
    v=fields(combined)
    assert v.index.is_unique
    names=sorted(fits.model_id.unique())
    np.testing.assert_allclose(v[names].values,fields(combined.iloc[::-1]).loc[v.index,names].values,atol=1e-12,rtol=1e-12,equal_nan=True)
    coeff=[];baselines=[];errors=[]
    for fold,train,test in folds(data,ext,js(o/'config.json')):
        mode='blocked' if fold=='blocked' else 'strict'
        for k in ('key','system','series_id','source_group','obs_id'):
            assert not set(train[k])&set(test[k])
        tr=train.to_dict('records')
        y=train.low.to_list();wt=weights(tr)
        digest=train_hash(tr)
        meta=dict(variant=mode,fold=fold,n_train=len(train),n_systems=train.system.nunique(),train_hash=digest)
        base=controls(y,wt)
        baselines.append(dict(**meta,**base))
        for m,g in fits[fits.fold==fold].groupby('model_id'):
            assert set(g.train_ids)=={' '.join(train.obs_id)} and g.a.nunique()==g.b.nunique()==1
            x=v.loc[train.obs_id,m].to_list()
            a,b=solve(x,y,wt)
            np.testing.assert_allclose([a,b],[g.a.iloc[0],g.b.iloc[0]],rtol=1e-12,atol=1e-12)
            cert=certificate(x,y,wt,a,b)
            assert cert['train_loss']<=base['constant_loss']+1e-9
            missing=0
            for i in test.obs_id:
                row=ref.loc[(mode,m,i)]
                assert row.train_hash==digest and int(row.n_train)==len(tr)
                z=float(v.loc[i,m])
                if not math.isfinite(z):
                    assert m=='W14_gamma' and pd.isna(row.pred_mm)
                    missing+=1
                    continue
                assert abs(z-row.score)<1e-10 and abs(z-row.raw_score)<1e-10
                errors.append(abs(a+b*z-row.pred_mm))
            coeff.append(dict(**meta,model=m,a=a,b=b,zero=int(b==0),xmin=min(x),xmax=max(x),
                              n_test=len(test),n_valid=len(test)-missing,**cert))
    assert len(coeff)==281 and len(errors)==6732 and max(errors)<1e-10
    out.mkdir(exist_ok=True,parents=True)
    for name,rows in [('coefficients',coeff),('constants',baselines)]:
        with (out/(name+'.csv')).open('w',encoding='utf8',newline='') as h:
            writer=csv.DictWriter(h,rows[0],lineterminator='\n')
            writer.writeheader();writer.writerows(rows)
    print(len(coeff),'certified fits',len(errors),'predictions, maximum error',max(errors))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    run(**vars(ap.parse_args()))
