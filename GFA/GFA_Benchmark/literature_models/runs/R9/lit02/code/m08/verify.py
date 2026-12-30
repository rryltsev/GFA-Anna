"""Independent replay from read-only labels/splits with deliberately scrambled test labels."""
import argparse
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import sklearn
from metrics import metric
from dataio import read, write, js, block, sha
from train import (SEEDS, MODEL, ONE, MAT, DEVICE, torch, verify_sources, architecture, fit, features, infer)

warnings.filterwarnings("ignore",message="enable_nested_tensor is True, but self.use_nested_tensor is False because encoder_layer.self_attn.batch_first was not True.*")


def verify(base, out, maps, mat2vec=False):
    model_id = 'M08_mat2vec' if mat2vec else MODEL
    verify_sources()
    c = js(base/'snapshot.json')['config']
    d = read(base/'labels.csv')
    pool = pd.concat([d,read(base/'training_blocked.csv')],ignore_index=True)
    seed_file = read(out/'seeds.csv')
    assert len(seed_file) == len(d)*2*len(SEEDS)
    assert seed_file.status.eq('ok').all() and seed_file.model_id.eq(model_id).all()
    author = architecture(MAT if mat2vec else ONE)
    z = {e:i for i,e in enumerate(pd.read_csv(ONE,index_col=0).index,1)}
    rows, by_series = [], []
    for fold in ['blocked',*sorted(d.system.unique())]:
        spec = read(base/'splits'/f'{fold}.csv')
        test = d if fold=='blocked' else d[d.system.eq(fold)]
        poisoned = pool.sample(frac=1,random_state=99).copy()
        poisoned.loc[poisoned.obs_id.isin(test.obs_id),'low'] = -1000.
        tr = poisoned[poisoned.obs_id.isin(spec.obs_id[spec.role.eq('train')])].sort_values('obs_id')
        te = poisoned[poisoned.obs_id.isin(test.obs_id)]
        assert not any(block(tr,te))
        # Construct two deliberately leaking rows only for a test of the exclusion function.
        planted = tr.iloc[:2].copy()
        planted.loc[planted.index[0],'source_group'] = te.iloc[0].source_group
        planted.loc[planted.index[1],'system'] = te.iloc[0].system+'-Xe'
        leak = block(planted,te)
        assert 'source' in leak[0] and 'system_or_superset' in leak[1]
        xs = features(te,z)
        pred = seed_file[seed_file.fold.eq(fold)].pivot(index='obs_id',columns='seed',values='pred_mm')
        assert sorted(pred.index)==sorted(te.obs_id)
        states = []
        for seed in SEEDS:
            state,_ = fit(author,tr,seed,z)
            values = infer(state,*xs)[:,0]
            expected = pred.loc[te.obs_id,seed].to_numpy()
            np.testing.assert_allclose(values,expected,atol=1e-6,rtol=1e-6)
            rows.append(dict(fold=fold,seed=seed,check='refit_target_permutation',
                             n=len(values),max_abs_mm=float(np.abs(values-expected).max()),status='ok'))
            states.append(state)
        if maps and fold!='blocked':
            for n in c['grids']:
                name = f'{fold}_{n}.npz'
                ix = np.unique(np.linspace(0,n*n-1,17,dtype=int))
                with np.load(base/'maps'/name,allow_pickle=False) as f:
                    frac = torch.tensor(f['fractions'][ix],dtype=torch.float32,device=DEVICE)
                ids = torch.tensor([z[e] for e in fold.split('-')],device=DEVICE).expand(len(ix),3)
                values = np.mean([infer(state,ids,frac)[:,0] for state in states],axis=0,dtype=np.float64)
                with np.load(out/'maps'/name,allow_pickle=False) as f:
                    assert f[model_id].shape==(n*n,) and np.isfinite(f[model_id]).all()
                    expected = f[model_id][ix]
                np.testing.assert_allclose(values,expected,atol=3e-5,rtol=3e-5)
                rows.append(dict(fold=fold,seed='mean3',check='grid_'+str(n),n=len(ix),
                                 max_abs_mm=float(np.abs(values-expected).max()),status='ok'))
        del states,state
        pred['mean3'] = pred.mean(axis=1)
        for (sid,system), g in test.groupby(['series_id','system']):
            for seed in pred:
                p = pred.loc[g.obs_id,seed].to_numpy()
                result = metric(g.low.to_numpy(),p,c['tie'],p)
                by_series.append(dict(system=system,series=sid,variant='blocked' if fold=='blocked' else 'strict',
                                      seed=str(seed),**result))
    write(out/'replay.csv',rows)
    by_series = pd.DataFrame(by_series)
    write(out/'by_series.csv',by_series)
    keys = ['variant','seed']
    stats = by_series.groupby(keys+['system'])[['C','hit2','regret2','mae','rmse','bias']].mean().groupby(keys).mean()
    write(out/'summary.csv',stats.reset_index())
    print(stats)
    print('Checks',len(rows),'max delta',max(row['max_abs_mm'] for row in rows),'SHA256',sha(out/'seeds.csv'))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--maps',action='store_true')
    p.add_argument('--mat2vec',action='store_true')
    args = p.parse_args()
    verify(args.base,args.out,args.maps,args.mat2vec)
