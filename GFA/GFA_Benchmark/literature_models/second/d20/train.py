"""Forrest & Greer (2022) D20, benchmark-only PyTorch adaptation.

No author labels or author-trained weights are used here. Run from GFA_Benchmark.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import argparse
import numpy as np
import pandas as pd
import sklearn
from torch_env import torch
from features_d20 import features, MissingProperties

torch.set_num_threads(1)
torch.use_deterministic_algorithms(True)
torch.set_default_dtype(torch.float64)
nn = torch.nn
F = nn.functional
SEEDS = (20261228,20261229,20261230)
IDS = ('D20_multi','D20_single')
THERMAL = ('Tl','Tg','Tx','deltaT')
WEIGHTS = torch.tensor([.001,.01,.01,1.])


class Tower(nn.Module):
    """Independent heads batched together. Any unused input weights stay zero."""
    def __init__(self,widths,depth):
        super().__init__()
        self.weights = nn.ParameterList()
        self.bias = nn.ParameterList()
        for _ in range(depth):
            w = torch.zeros(len(widths),max(widths),64)
            for h,size in enumerate(widths):
                nn.init.xavier_uniform_(w[h,:size])
            self.weights.append(nn.Parameter(w))
            self.bias.append(nn.Parameter(torch.zeros(len(widths),1,64)))
            widths = [64]*len(widths)

    def forward(self,x):
        for j,(w,b) in enumerate(zip(self.weights,self.bias)):
            if j:
                x = F.dropout(x,p=.3,training=self.training)
            x = torch.relu(torch.baddbmm(b,x,w))
        return x

    @torch.no_grad()
    def constrain(self):
        for w,b in zip(self.weights,self.bias):
            for t,axis in ((w,1),(b,2)):
                norm = torch.linalg.vector_norm(t,dim=axis,keepdim=True)
                t.mul_(norm.clamp(max=3)/(1e-7+norm))


class Network(nn.Module):
    def __init__(self,multi):
        super().__init__()
        self.multi=multi
        self.shared=Tower([39],3)
        if multi:
            # LN of a single scalar per row equals its learned beta exactly.
            # This permits computing the first five heads concurrently.
            self.beta=nn.Parameter(torch.zeros(4))
            self.register_buffer('prefix',(torch.arange(4)[None,:]<torch.arange(5)[:,None]))
            self.aux=Tower([64,65,66,67,68],5)
            self.temp_w=nn.Parameter(torch.zeros(4,64,1))
            for w in self.temp_w.unbind():
                nn.init.xavier_uniform_(w)
            self.temp_b=nn.Parameter(torch.zeros(4))
            self.gfa=nn.Linear(64,3)
            self.gfa_norm=nn.LayerNorm(3,eps=.001)
        self.d=Tower([71 if multi else 64],5)
        self.d_out=nn.Linear(64,1)
        for layer in self.modules():
            if isinstance(layer,nn.Linear):
                nn.init.xavier_uniform_(layer.weight)
                nn.init.zeros_(layer.bias)
        self.towers=[m for m in self.modules() if isinstance(m,Tower)]

    def forward(self,x):
        z=self.shared(x[None])[0]
        temp=logits=None
        if self.multi:
            prior=(self.beta*self.prefix)[:,None,:].expand(-1,len(x),-1)
            y=self.aux(torch.cat((z[None].expand(5,-1,-1),prior),2))
            temp=F.softplus(torch.bmm(y[:4],self.temp_w).squeeze(-1).T+self.temp_b)
            logits=self.gfa(y[4])
            g=self.gfa_norm(torch.softmax(logits,dim=1))
            z=torch.cat((z,prior[-1],g),1)
        diam=F.softplus(self.d_out(self.d(z[None])[0])).flatten()
        return diam,temp,logits


def masked_huber(pred,y):
    mask=torch.isfinite(y)&(y!=-1)
    return F.huber_loss(pred,torch.where(mask,y,pred.detach()),reduction='none')


def targets(train):
    assert train.low.eq(train.high).all() and (train.low>.15).all()
    t=train[['Tl','Tg','Tx']].apply(pd.to_numeric,errors='raise').copy()
    assert train.temperature_unit.loc[t.notna().any(axis=1)].isin(('C','K')).all()
    t=t.add(train.temperature_unit.eq('C').astype(float)*273.15,axis=0)
    t['deltaT']=t.Tx-t.Tg
    assert (t.to_numpy()[t.notna().to_numpy()]>0).all()
    return (torch.as_tensor(train.low.to_numpy(float)),torch.as_tensor(t.to_numpy(float)),
            torch.full((len(train),),2,dtype=torch.long))


def learn(x,ys,multi,seed,epochs=1000):
    torch.manual_seed(seed)
    model=Network(multi)
    opt=torch.optim.Adam(model.parameters(),lr=.01,eps=1e-7,foreach=True)
    y,t,g=ys
    best=lrbest=np.inf
    since_lr=cool=0
    for epoch in range(1,epochs+1):
        order=torch.randperm(len(x))
        avg=0.
        for idx in order.split(256):
            opt.zero_grad(set_to_none=True)
            d,temp,logits=model(x[idx])
            loss=masked_huber(d,y[idx]).mean()
            if multi:
                loss=loss+masked_huber(temp,t[idx]).mean(0)@WEIGHTS+.01*F.cross_entropy(logits,g[idx])
            loss=loss+.0001*sum(w.square().sum() for tower in model.towers for w in tower.weights)
            loss.backward()
            opt.step()
            for tower in model.towers:
                tower.constrain()
            avg+=float(loss.detach())*len(idx)/len(x)
        if not np.isfinite(avg):
            raise ArithmeticError('nonfinite training loss')
        if cool:
            cool-=1
            since_lr=0
        if avg<lrbest-.01:
            lrbest=avg
            since_lr=0
        elif not cool:
            since_lr+=1
            if since_lr>=111:
                opt.param_groups[0]['lr']*=.5
                since_lr=0
                cool=55
        if avg<best-.001:
            best=avg
            best_epoch=epoch
            state={k:v.clone() for k,v in model.state_dict().items()}
        if epoch-best_epoch>=333:
            break
    model.load_state_dict(state)
    return model.eval(),dict(epochs=epoch,best_epoch=best_epoch,loss=best,last_lr=opt.param_groups[0]['lr'])


@torch.inference_mode()
def predict(model,features_tensor):
    return torch.cat([model(x)[0] for x in features_tensor.split(8192)]).numpy()


def describe(data):
    array=np.empty((len(data),39))
    reasons={}
    for system,indices in data.groupby('system').indices.items():
        try:
            array[indices]=features(system.split('-'),data.iloc[indices][['x1','x2','x3']])
        except MissingProperties as e:
            array[indices]=np.nan
            reasons[system]=str(e)
    return pd.DataFrame(array,index=data.index),reasons


def run(base,out,maps):
    out.mkdir(parents=True,exist_ok=True)
    if maps:
        (out/'maps').mkdir(exist_ok=True)
    data=pd.concat([pd.read_csv(base/f) for f in ('labels.csv','training_blocked.csv')])
    data=data.set_index('obs_id',verify_integrity=True)
    feat,reasons=describe(data)
    rows=[]
    fits=[]
    for split in sorted((base/'splits').glob('*.csv')):
        fold=split.stem
        if fold=='extended_ids':
            continue
        start=perf_counter()
        s=pd.read_csv(split)
        assert s.obs_id.is_unique and s.role.isin(['train','test','excluded']).all()
        train=data.loc[s.loc[s.role=='train','obs_id']]
        test=data.loc[s.loc[s.role=='test','obs_id']]
        assert len(test)>0 and len(train)>0
        for col in ['system','series_id','source_group','key']:
            assert not set(train[col])&set(test[col]),(fold,col)
        valid=feat.loc[train.index].notna().all(axis=1)
        dropped=train.index[~valid]
        train=train.loc[valid]
        if not len(train):
            raise ValueError('all training rows lack descriptors: '+str(reasons))
        x=feat.loc[train.index].to_numpy()
        mean=x.mean(0)
        sigma=np.maximum(x.std(0),1e-7)
        def standardize(a):
            return torch.as_tensor(np.ascontiguousarray((a-mean)/sigma))
        X=standardize(x)
        X_test=standardize(feat.loc[test.index].to_numpy())
        ys=targets(train)
        models={k:[] for k in IDS}
        for model_id in IDS:
            multi=model_id==IDS[0]
            for seed in SEEDS:
                model,diagnostics=learn(X,ys,multi,seed)
                models[model_id].append(model)
                pred=predict(model,X_test)
                fields=dict(fold=fold,model_id=model_id,seed=seed)
                fits.append(dict(**fields,n_train=len(train),n_test=len(test),n_dropped=len(dropped),
                                 dropped_ids='|'.join(dropped),feature_count=39,train_hash=sha256(
                                 '\n'.join(train.index).encode()).hexdigest(),GFA_classes=int(multi),
                                 **{'n_'+k:int(multi)*int(torch.isfinite(ys[1][:,i]).sum())
                                    for i,k in enumerate(THERMAL)},**diagnostics))
                for obs_id,mm,system in zip(test.index,pred,test.system):
                    reason=reasons.get(system,'')
                    assert np.isfinite(mm) or reason
                    rows.append(dict(**fields,obs_id=obs_id,pred_mm=mm,
                                     status='missing' if reason else 'ok',reason=reason))
        pd.DataFrame(rows)[['fold','obs_id','model_id','seed','pred_mm','status','reason']].to_csv(out/'seeds.csv',index=False)
        pd.DataFrame(fits).to_csv(out/'fits.csv',index=False)
        if maps and fold!='blocked':
            assert set(test.system)=={fold}
            for size in [100,200,400]:
                name=f'{fold}_{size}.npz'
                with np.load(base/'maps'/name,allow_pickle=False) as z:
                    fractions=z['fractions']
                if fold not in reasons:
                    fm=standardize(features(fold.split('-'),fractions))
                    results={k:np.mean([predict(m,fm) for m in ensemble],axis=0)
                             for k,ensemble in models.items()}
                    assert all(np.isfinite(v).all() for v in results.values())
                else:
                    results={k:np.full(len(fractions),np.nan) for k in IDS}
                np.savez_compressed(out/'maps'/name,**results)
        print(f'{fold} train={len(train)} test={len(test)} {perf_counter()-start:.1f}s',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--maps',action='store_true')
    args=parser.parse_args()
    run(**vars(args))
