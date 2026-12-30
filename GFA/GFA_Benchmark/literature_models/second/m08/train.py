"""Wang et al. CrabNet, authors' one-hot variant. Dmax adaptation from fresh weights."""
from __future__ import annotations

import argparse
import hashlib
import importlib.machinery
import importlib.util
import math
import os
import warnings
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
import numpy as np
import pandas as pd
import sklearn
from dataio import XYZ, block, digest, dump, js, read, sha, split, write
from torch_env import torch

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parents[1] / 'assets' / 'xlit'
MODEL = 'M08_CrabNet'
PIN = '457b4d4835737ecbe4dd33e53174bd818bd82143'
SEEDS = (20261228, 20261229, 20261230)
STEPS = 40
ONE = HERE / 'onehot.csv'
MAT = ASSETS / 'M08_mat2vec.csv'
SRC = ASSETS / 'M08_kingcrab.py.data'
DEVICE = 'cuda' if torch.cuda.is_available() else 'cpu'
torch.use_deterministic_algorithms(True)
torch.backends.cuda.matmul.allow_tf32 = False
torch.backends.cuda.enable_flash_sdp(False)
torch.backends.cuda.enable_mem_efficient_sdp(False)
warnings.filterwarnings("ignore", message="enable_nested_tensor is True, but self.use_nested_tensor is False because encoder_layer.self_attn.batch_first was not True.*")


def verify_sources():
    """Only load the reviewed kingcrab.py. Other archived source files are text evidence."""
    files = {SRC: 'crabnet/kingcrab.py',
             ASSETS/'M08_model.py.data': 'crabnet/model.py',
             ASSETS/'M08_train_crabnet.py.data': 'publication_CrabNet/train_crabnet.py',
             MAT: 'data/element_properties/mat2vec.csv',
             ONE: 'data/element_properties/onehot.csv',
             HERE/'utils.py.data': 'utils/utils.py',
             HERE/'LICENSE_crabnet.md': 'LICENSE.md'}
    tree = js(ASSETS/'M08.json')
    assert tree['sha'] == PIN
    upstream = {r['path']:r['sha'] for r in tree['tree']}
    refs = []
    for path, name in files.items():
        raw = path.read_bytes()
        blob = hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\x00'+raw).hexdigest()
        if blob != upstream[name]:
            raise ValueError(f'Unexpected revision of {name}')
        refs.append(dict(file=path.name, sha256=sha(path), git_blob=blob,
                         url=f'https://github.com/anthony-wang/CrabNet/blob/{PIN}/{name}'))
    if sha(SRC) != 'bc4918199d1b9df95d5781a5e195cc90003f4e2298b0d326f09019cc4eaf985f':
        raise ValueError('Only the reviewed kingcrab.py may be loaded')
    return refs


def architecture(table):
    loader = importlib.machinery.SourceFileLoader('_reviewed_kingcrab', str(SRC))
    code = importlib.util.module_from_spec(importlib.util.spec_from_loader(loader.name, loader))
    loader.exec_module(code)
    # This is the sole data-path substitution. Keep the source and all layers unchanged.
    def embedding(file, index_col):
        assert file == 'data/element_properties/mat2vec.csv' and index_col == 0
        return pd.read_csv(table, index_col=index_col)
    code.pd = SimpleNamespace(read_csv=embedding)
    return code.CrabNet


def features(frame, z):
    # Canonical order gives identical input for all permutations of a chemical formula.
    ids = np.array([[z[e] for e in s.split('-')] for s in frame.system], dtype=np.int64)
    f = frame[XYZ].to_numpy(dtype=np.float32)
    assert ids.shape == f.shape and (f>0).all() and np.allclose(f.sum(1), 1)
    return torch.as_tensor(ids,device=DEVICE), torch.as_tensor(f,device=DEVICE)


def robust_l1(output, target):
    p, log_std = output.unbind(-1)
    return (math.sqrt(2.)*(p-target).abs()*torch.exp(-log_std)+log_std).mean()


@torch.inference_mode()
def test_architecture(z):
    """Check both original tables and the two output channels by explicit mean and gate."""
    a = pd.read_csv(ONE,index_col=0)
    b = pd.read_csv(MAT,index_col=0)
    assert a.index.equals(b.index) and len(z)==118 and b.shape==(118,200)
    assert np.array_equal(a.values,np.eye(118))
    assert (z['Al'],z['O'],z['Cu'],z['Zr']) == (13,8,29,40)
    result = {}
    for table in [MAT,ONE]:
        net = architecture(table)().eval()
        assert (net.d_model,net.N,net.heads,net.out_dims)==(512,3,4,3)
        ids = torch.tensor([[13,8,0],[29,40,0],[27,74,5]])
        f = torch.tensor([[.4,.6,0],[.5,.5,0],[.54,.30,.16]])
        pred = net(ids,f)
        assert pred.shape==(3,2) and torch.isfinite(pred).all()
        net.avg = False
        atomic = net(ids,f)
        assert atomic.shape == (3,3,3)
        m = torch.stack([v[t>0].mean(0) for t,v in zip(ids,atomic)])
        # Authors' gate acts only on prediction, not log standard deviation.
        manual = torch.stack([m[:,0]/(1+torch.exp(-m[:,2])),m[:,1]],dim=-1)
        torch.testing.assert_close(pred,manual,atol=1e-6,rtol=1e-6)
        net.avg = True
        torch.testing.assert_close(pred[:2],net(ids[:2,:2],f[:2,:2]),atol=1e-5,rtol=1e-5)
        result[table.name] = dict(init_seed=42,device='cpu',output=pred.tolist(),
                                 n_parameters=sum(p.numel() for p in net.parameters() if p.requires_grad),
                                 max_gate_error=float((manual-pred).abs().max()))
    assert abs(robust_l1(torch.tensor([[1.,0.],[0.,0.]]),torch.tensor([0.,0.])).item()-1/math.sqrt(2.)) < 1e-7
    return result


def fit(net_class, frame, seed, z, val=None):
    torch.manual_seed(seed)
    model = net_class().to(DEVICE)
    ids,f = features(frame,z)
    y = torch.tensor(frame.low.values,dtype=torch.float32,device=DEVICE)
    mu, sd = y.mean(), y.std()
    if not (len(y)>1 and torch.isfinite(sd) and sd>0):
        raise ValueError('Non-variable training targets')
    target = (y-mu)/sd
    batch = min(4096,max(128,2**round(math.log2(len(y))-4)))
    opt = torch.optim.AdamW(model.parameters(),lr=1e-4,weight_decay=.01)
    checks = {}
    for epoch in range(1,STEPS+1):
        model.train()
        for take in torch.randperm(len(y),device=DEVICE).split(batch):
            x = f[take]
            perturbed = (x*(1+.02*torch.randn_like(x))).clamp(0,1)
            perturbed = perturbed/perturbed.sum(1,keepdim=True)
            opt.zero_grad(set_to_none=True)
            loss = robust_l1(model(ids[take],perturbed),target[take])
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            opt.step()
        if val is not None and epoch in [10,20,30,40]:
            p = infer((model,mu,sd),*features(val,z))[:,0]
            checks[f'val_mae_{epoch}'] = float(np.mean(np.abs(val.low.to_numpy()-p)))
    return (model.eval(),mu,sd),dict(epochs=STEPS,batch=batch,train_n=len(y),mu=float(mu),sd=float(sd),
                                      loss_final=float(loss.detach()),**checks)


@torch.inference_mode()
def infer(fit_state,ids,frac):
    model,mu,sd = fit_state
    y = model.eval()(ids,frac)
    ans = torch.stack([mu+sd*y[:,0],sd*torch.exp(y[:,1])],-1).cpu().numpy()
    assert np.isfinite(ans).all()
    return ans


def grid_predict(states, z, fold, root, out, grids, model_id):
    for n in grids:
        name = f'{fold}_{n}.npz'
        source = root / 'maps' / name
        with np.load(source,allow_pickle=False) as base:
            X = base['fractions']
        assert X.shape==(n*n,3) and (X>0).all() and np.allclose(X.sum(1),1)
        ids = torch.tensor([z[e] for e in fold.split('-')],device=DEVICE)
        frac = torch.tensor(X,dtype=torch.float32,device=DEVICE)
        pred = np.concatenate([np.mean([infer(m,ids.expand(len(x),3),x)[:,0] for m in states],
                                        axis=0,dtype=np.float64) for x in frac.split(4096)])
        path = out/'maps'/name
        np.savez_compressed(path,**{model_id:pred})
        with np.load(path,allow_pickle=False) as stored:
            assert np.array_equal(stored[model_id],pred)
        yield dict(fold=fold,n=n,source_sha256=sha(source),sha256=sha(path),min_mm=pred.min(),max_mm=pred.max())


def inner_fold(frame, cfg):
    # Predefined group holdout. No epoch, hyperparameter or ensemble member is selected on this check.
    for name in sorted(frame.system.unique(),key=digest):
        val = frame[frame.system.eq(name)]
        tr = frame[np.array(split(frame,val,cfg))=='']
        if len(tr)>1 and tr.low.nunique()>1:
            assert not any(block(tr,val))
            return tr,val
    raise ValueError('No admissible inner group split')


def execute(root, out, maps, mat2vec=False):
    model_id = 'M08_mat2vec' if mat2vec else MODEL
    table = MAT if mat2vec else ONE
    out.mkdir(parents=True,exist_ok=True)
    if maps:
        (out/'maps').mkdir(exist_ok=True)
    write(out/'sources.csv',verify_sources())
    one = pd.read_csv(ONE,index_col=0)
    z = {e:i for i,e in enumerate(one.index,1)}
    tests = test_architecture(z)
    cfg = js(root/'snapshot.json')['config']
    net_class = architecture(table)
    dump(out/'checks.json',dict(snapshot=cfg['snapshot'],device=DEVICE,torch=torch.__version__,
                                gpu=torch.cuda.get_device_name() if DEVICE=='cuda' else None,
                                threads=torch.get_num_threads(),script_sha256=sha(__file__),tests=tests,
                                model_id=model_id,table=table.name,independence='unknown' if mat2vec else 'clear'))
    print('Architecture checks passed', tests, flush=True)
    d,b = read(root/'labels.csv'),read(root/'training_blocked.csv')
    ids = pd.concat([d,b],ignore_index=True).set_index('obs_id',drop=False,verify_integrity=True)
    runs,validations,preds,grids = [],[],[],[]
    for fold in ['blocked',*sorted(d.system.unique())]:
        start = perf_counter()
        spec = read(root/'splits'/f'{fold}.csv')
        assert spec.obs_id.is_unique
        tr = ids.loc[sorted(spec.loc[spec.role.eq('train'),'obs_id'])]
        te = ids.loc[sorted(spec.loc[spec.role.eq('test'),'obs_id'])]
        pool = b if fold=='blocked' else d
        assert set(te.obs_id)==set(d.obs_id if fold=='blocked' else d.obs_id[d.system.eq(fold)])
        assert not any(block(tr,te))
        assert set(tr.obs_id)==set(pool.obs_id[np.array(split(pool,te,cfg))==''])
        train_hash = digest(tr[['obs_id','system','source_group','key','low']].to_csv(index=False,lineterminator='\n'))
        a,v = inner_fold(tr,cfg)
        inner, info = fit(net_class,a,SEEDS[0],z,v)
        del inner
        validations.append(dict(fold=fold,seed=SEEDS[0],held_system=v.system.iloc[0],
                                training_ids=' '.join(a.obs_id),validation_ids=' '.join(v.obs_id),**info))
        xs = features(te,z)
        states = []
        for seed in SEEDS:
            tic = perf_counter()
            state, info = fit(net_class,tr,seed,z)
            ans = infer(state,*xs)
            reverse = te.iloc[::-1].copy()
            reverse['low'] = -9999.
            after = infer(state,*features(reverse,z))[::-1]
            change = infer(state,xs[0].flip(1),xs[1].flip(1))
            np.testing.assert_allclose(ans,after,atol=3e-5,rtol=3e-5)
            np.testing.assert_allclose(ans,change,atol=3e-5,rtol=3e-5)
            runs.append(dict(fold=fold,model_id=model_id,seed=seed,train_hash=train_hash,n_test=len(te),
                             n_systems=tr.system.nunique(),n_sources=tr.source_group.nunique(),
                             row_max_abs=float(np.abs(after-ans).max()),permutation_max_abs=float(np.abs(change-ans).max()),
                             seconds=perf_counter()-tic,**info))
            preds.extend(dict(fold=fold,obs_id=i,model_id=model_id,seed=seed,pred_mm=float(y),
                              status='ok',reason='',sigma_mm=float(s)) for i,(y,s) in zip(te.obs_id,ans))
            states.append(state)
        write(out/'seeds.csv',preds)
        write(out/'fits.csv',runs)
        write(out/'validation.csv',validations)
        print(fold,'n=',len(tr),'test=',len(te),'fit seconds=',round(perf_counter()-start,2),flush=True)
        if maps and fold!='blocked':
            grids.extend(grid_predict(states,z,fold,root,out,cfg['grids'],model_id))
            write(out/'grids.csv',grids)
            print(fold,'maps done, total seconds=',round(perf_counter()-start,2),flush=True)
        del states,state
    t = pd.DataFrame(preds)
    assert len(t)==len(d)*len(SEEDS)*2 and not t.duplicated(['fold','obs_id','seed']).any()
    print('OK',len(t),'predictions',len(grids),'grids',flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--maps',action='store_true')
    parser.add_argument('--mat2vec',action='store_true',help='Diagnostic embedding with uncertain pretraining overlap')
    args = parser.parse_args()
    execute(args.base,args.out,args.maps,args.mat2vec)
