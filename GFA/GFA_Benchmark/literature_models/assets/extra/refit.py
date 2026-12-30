"""M13 diagnostic transfer and two refits. Only the constants inferred from SI3,
not its targets or weights, are used for independent training. No MATLAB required.
"""
from pathlib import Path
import argparse,hashlib,json,itertools
import numpy as np
import pandas as pd
from scipy.io import loadmat
from threadpoolctl import threadpool_limits
from replay import features,flatten,p

SEEDS=(20261228,20261229,20261230)
EPOCHS=(10,25,50,100)
def read(path):return pd.read_csv(path,dtype={'obs_id':str},float_precision='round_trip')
def hash_string(text):return hashlib.sha256(text.encode()).hexdigest()
def external_features(frame,reference,root):
    b=read(reference/'M13_properties.csv').set_index('element')
    vals=read(reference/'M13_pairs.csv')
    physics={tuple(sorted(r.split()[:2])):float(r.split()[2]) for r in (root/'raw/tak.tsv').read_text().splitlines()[1:]}
    authority={(r.first,r.second):round(r.least_norm_value,8) for r in vals.itertuples() if r.unique}
    idx={e:i for i,e in enumerate(b.index)}
    x=np.zeros((len(frame),len(idx)))
    reasons=[]
    for r in frame.itertuples():
        es=r.system.split('-')
        reasons.append(','.join('-'.join(pair) for pair in itertools.combinations(sorted(es),2) if pair not in authority))
    for i,r in enumerate(frame.itertuples()):
        es=r.system.split('-')
        if any(e not in idx for e in es):
            x[i,:]=np.nan
            continue
        for e,v in zip(es,(r.x1,r.x2,r.x3)):x[i,idx[e]]=v
    def make(tab):
        h=np.zeros((len(idx),len(idx)))
        for (a,e),v in tab.items():
            if a in idx and e in idx:h[idx[a],idx[e]]=h[idx[e],idx[a]]=v
        bad=[any(pair not in tab for pair in itertools.combinations(sorted(r.split('-')),2)) for r in frame.system]
        x25=features(x,b.values,h)
        x25[bad]=np.nan
        return x25
    return make(authority),make(physics),np.array(reasons)

def train_net(x,y,t,seed,sizes,epochs,save=None):
    # NumPy Adam, full batch, linear output and three tanh layers.
    # Scaling maps the training span to [-1,+1], as in MATLAB mapminmax.
    def scale(v):
        return (v-x.min(0))/np.where(np.ptp(x,axis=0)>1.e-14,np.ptp(x,axis=0),1)*2-1
    tr,te=scale(x),scale(t)
    ymin,yr=y.min(),max(np.ptp(y),1e-12)
    target=((y-ymin)*2/yr-1)[:,None]
    rng=np.random.default_rng(seed)
    dims=(tr.shape[1],*sizes,1)
    W=[]
    for a,b in zip(dims[:-1],dims[1:]):
        w=rng.uniform(-np.sqrt(6/(a+b)),np.sqrt(6/(a+b)),(a+1,b))
        w[-1]=0
        W.append(w)
    M=[np.zeros_like(w) for w in W]
    V=[np.zeros_like(w) for w in W]
    def network(v):
        nodes=[]
        for i,w in enumerate(W):
            nodes.append(np.column_stack((v,np.ones(len(v)))))
            v=nodes[-1]@w
            if i<len(W)-1:v=np.tanh(v)
        return nodes,v
    pred=[]
    for ep in range(1,max(epochs)+1):
        nodes,yhat=network(tr)
        g=2*(yhat-target)/len(tr)
        for i in reversed(range(len(W))):
            grad=nodes[i].T@g
            g=(g@W[i][:-1].T)*(1-nodes[i][:,:-1]**2)
            M[i]=.9*M[i]+.1*grad
            V[i]=.999*V[i]+.001*grad**2
            W[i]-=.01*(M[i]/(1-.9**ep))/(np.sqrt(V[i]/(1-.999**ep))+1e-8)
        if ep in epochs:pred.append((network(te)[1].ravel()+1)*yr/2+ymin)
    if save is not None:
        save.append(lambda a:(network(scale(a))[1].ravel()+1)*yr/2+ymin)
    return np.array(pred)

def selection(train,arr,y,seed,arch):
    groups=sorted(set(train.source_group))
    if len(groups)<2:raise ValueError("Not enough independent training sources")
    data=[]
    for g in groups:
        mask=(train.source_group==g).values
        ix=np.flatnonzero(mask)
        sub=(~mask)&~train.system.isin(train.system[mask]).values
        if not sub.any():raise ValueError("No independent validation split")
        pred=train_net(arr[sub],y[sub],arr[ix],seed,arch,EPOCHS)
        data.append(((pred-y[ix])**2).mean(axis=1))
    score=np.mean(data,axis=0)
    return EPOCHS[int(np.argmin(score))],score

def save_maps(system,ref,root,out,models):
    import sys
    sys.path.insert(0,str(p.parents[1]/'src'))
    sys.path.insert(0,str(root))
    from predict import grid
    b=read(ref/'M13_properties.csv').set_index('element')
    physics={tuple(sorted(r.split()[:2])):float(r.split()[2]) for r in (root/'raw/tak.tsv').read_text().splitlines()[1:]}
    elems=system.split('-')
    valid=all(e in b.index for e in elems)
    H=np.zeros((3,3))
    for i,j in itertools.combinations(range(3),2):
        v=physics.get(tuple(sorted((elems[i],elems[j]))),np.nan)
        valid &= np.isfinite(v)
        H[i,j]=H[j,i]=v
    (out/'maps').mkdir(exist_ok=True)
    for n in [100,200,400]:
        xx=grid(n)
        pred={key:np.full(len(xx),np.nan) for key in models}
        if valid:
            table=b.loc[elems].values
            for j in range(0,len(xx),4096):
                z=features(xx[j:j+4096],table,H)
                for key,fns in models.items():
                    v=flatten(z,np.ones((2,2,20))) if key=='M13_CBNN' else z
                    if len(fns)==len(SEEDS):
                        pred[key][j:j+len(z)]=np.mean([fn(v) for fn in fns],axis=0)
        np.savez_compressed(out/'maps'/f'M13_{system}_{n}.npz',**pred)
    print('Maps',system,flush=True)

def run(data,out,ref,root,snapshot,maps=False):
    out.mkdir(exist_ok=True,parents=True)
    d=read(data/'labels.csv')
    df=pd.concat((d,read(data/'training_blocked.csv')),ignore_index=True)
    assert df.obs_id.is_unique
    exact,common,why=external_features(df,ref,root)
    df=df.set_index('obs_id',drop=False)
    output=[];seeds=[];fit=[]
    def add(rows,fold,model,variant,scores,hashvalue,n,reasons=None):
        for j,r in enumerate(rows.itertuples()):
            z=scores[:,j]
            m=float(z.mean())
            if len(z)==3:
                seeds.extend(dict(fold=fold,obs_id=r.obs_id,model_id=model,seed=k,raw_score=v) for k,v in zip(SEEDS,z))
            output.append(dict(snapshot=snapshot,fold=fold,obs_id=r.obs_id,system=r.system,series=r.series_id,source_group=r.source_group,
             model_id=model,variant=variant,seed='mean3' if len(z)==3 else 'author',raw_score=m,score=m,pred_mm=m,p_ge5='',
             status='ok' if np.isfinite(m) else 'unavailable',
             reason='' if np.isfinite(m) else ('unknown pair or element '+reasons[j] if reasons is not None else 'unsupported element or training row'),
             train_hash=hashvalue,seed_sd=float(z.std()),n_train=n,panel=r.panel))
    f=p/'D_max/CBNN_Dmax.mat'
    weights=loadmat(f,simplify_cells=True)
    from replay import forward
    for key,a in [('M13_author',exact),('M13_author_project_h',common)]:
        pred=np.full(len(d),np.nan)
        good=np.isfinite(a[:len(d)]).all(1)
        pred[good]=forward(a[:len(d)][good],weights)
        add(d,'SI3',key,'diagnostic',pred[None,:],hashlib.sha256(f.read_bytes()).hexdigest(),7300,why)
    aug=flatten(common,np.ones((2,2,20)))
    for split in [*sorted(d.system.unique()),'blocked']:
        ids=read(data/'splits'/(split+'.csv'))
        tr=df.loc[ids.loc[ids.role.eq('train'),'obs_id']].sort_index()
        te=df.loc[ids.loc[ids.role.eq('test'),'obs_id']].sort_index()
        assert not set(tr.system)&set(te.system) and not set(tr.source_group)&set(te.source_group)
        y=tr.low.values
        h=hash_string('\n'.join(f'{i}|{j:.17g}' for i,j in zip(tr.obs_id,y)))
        models={}
        for model,a,arch in [('M13_CBNN',aug,(10,10,10)),('M13_MLP',common,(25,20,5))]:
            models[model]=[]
            x=a[df.index.get_indexer(tr.index)]
            t=a[df.index.get_indexer(te.index)]
            preds=[]
            for seed in SEEDS:
                if not np.isfinite(x).all():
                    preds.append(np.full(len(t),np.nan))
                    continue
                n,loss=selection(tr,x,y,seed,arch)
                fit.append(dict(fold=split,model_id=model,seed=seed,n_train=len(tr),train_hash=h,train_ids=' '.join(tr.obs_id),n_test=len(te),
                      sources=len(set(tr.source_group)),epochs=n,**{f'mse_{k}':v for k,v in zip(EPOCHS,loss)}))
                preds.append(train_net(x,y,t,seed,arch,[n],models[model])[0])
            add(te,split,model,'blocked' if split=='blocked' else 'strict',np.array(preds),h,len(tr))
        if maps and split!='blocked':save_maps(split,ref,root,out,models)
    ans=pd.DataFrame(output)
    ans.to_csv(out/'M13_predictions.csv',index=False,encoding='utf-8-sig',float_format='%.17g')
    pd.DataFrame(seeds).to_csv(out/'M13_seeds.csv',index=False)
    pd.DataFrame(fit).to_csv(out/'M13_fits.csv',index=False)
    print(ans.groupby(['variant','model_id']).pred_mm.agg(['count','min','max']))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=p.parents[1]/'control')
    parser.add_argument('--ref',type=Path,default=p)
    parser.add_argument('--out',type=Path,default=p)
    parser.add_argument('--root',type=Path,default=p.parents[2])
    parser.add_argument('--snapshot',default='R9')
    parser.add_argument('--maps',action='store_true')
    args=parser.parse_args()
    with threadpool_limits(limits=1):run(args.data,args.out,args.ref,args.root,args.snapshot,args.maps)
