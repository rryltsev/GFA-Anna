"""Independent architecture control, not a reconstruction of Zhang et al."""
from dataio import *
import argparse,time
from torch_env import torch
from torch import nn
def encode(e,x):
    index=[ELEMENTS.index(z) for z in e]
    if max(index)>=100:raise KeyError(e)
    a=np.zeros((len(x),100),np.float32);a[:,index]=x
    return torch.from_numpy(a.reshape(-1,1,10,10))
def new():
    return nn.Sequential(nn.Conv2d(1,8,3,padding=1),nn.ReLU(),nn.Conv2d(8,8,3,padding=1),nn.ReLU(),
                         nn.MaxPool2d(2),nn.Flatten(),nn.Linear(200,32),nn.ReLU(),nn.Linear(32,1))
def matrix(frame):
    return torch.cat([encode(s.split('-'),x[None,:])for s,x in zip(frame.system,frame[XYZ].values)])
def train(u,seed):
    torch.manual_seed(seed)
    x=matrix(u);z=np.log10(u.low.to_numpy())
    mu,sd=z.mean(),max(z.std(),1.e-8)
    y=torch.tensor((z-mu)/sd,dtype=torch.float32)
    m=new();opt=torch.optim.AdamW(m.parameters(),lr=.002)
    for j in range(100):
        loss=(m(x)[:,0]-y).square().mean()
        opt.zero_grad();loss.backward();opt.step()
    m.eval()
    def predict(v):
        with torch.no_grad():
            a=np.concatenate([m(i)[:,0].numpy() for i in v.split(2048)])
            return 10**(mu+sd*a.astype(float))
    return predict
def main(a):
    torch.use_deterministic_algorithms(True)
    c=js(a.base/'config.json');d=read(a.base/'labels.csv');b=read(a.base/'training_blocked.csv')
    o=a.out;(o/'maps').mkdir(exist_ok=True,parents=True)
    chk=encode(['Ho','Al','Co'],np.array([[.55,.25,.2]])).view(100)
    assert torch.allclose(chk[[12,26,66]],torch.tensor([.25,.2,.55])) and chk.count_nonzero()==3
    rows=[];logs=[];key='CTRL_CNN100'
    for name,u,t in folds(d,b,c):
        start=time.perf_counter();params=[]
        ok=[all(z in ELEMENTS[:100] for z in s.split('-')) for s in u.system]
        u=u[ok]
        for seed in c['seeds']:
            params.append(train(u,seed))
        t_train=time.perf_counter()-start
        for s,g in t.groupby('system'):
            e=s.split('-');good=all(z in ELEMENTS[:100]for z in e)
            x=g[XYZ].values
            if good:
                te=encode(e,x)
                assert torch.equal(te,encode(e[::-1],x[:,::-1]))
            for seed,net in zip(c['seeds'],params):
                pred=net(te)if good else np.full(len(g),np.nan)
                if good:np.testing.assert_allclose(pred,net(te.flip(0))[::-1],rtol=1.e-5)
                rows.extend((name,i,key,seed,z,'ok' if good else 'missing',''if good else 'outside_H_Fm')for i,z in zip(g.obs_id,pred))
            if name=='blocked' or not a.maps or not good:continue
            for n in c['grids']:
                with np.load(a.base/'maps'/f'{s}_{n}.npz') as f:grid=encode(e,f['fractions'])
                z=np.mean([m(grid)for m in params],axis=0)
                np.savez_compressed(o/'maps'/f'{s}_{n}.npz',**{key:z})
        logs.append(dict(fold=name,model_id=key,n_train=len(u),train_hash=digest('\n'.join(u.obs_id)),train_seconds=t_train,total_seconds=time.perf_counter()-start))
        print(name,round(logs[-1]['total_seconds'],1),flush=True)
    write(o/'seeds.csv',pd.DataFrame(rows,columns='fold obs_id model_id seed pred_mm status reason'.split()))
    write(o/'fits.csv',logs)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=P);ap.add_argument('--out',type=P);ap.add_argument('--maps',action='store_true')
    main(ap.parse_args())
