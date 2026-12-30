"""Local M08 audit and fresh D01 fits. No external executable Python or serialized weights."""
import os,sys,csv,hashlib,json,time
from pathlib import Path
from collections import Counter
os.environ.setdefault('CUBLAS_WORKSPACE_CONFIG',':4096:8')
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('CUDA_CACHE_DISABLE','1')
import numpy as np

A=Path('raw/access')
D=Path('data')
PLAN=Path('splits/meltspin.json')
CONFIG=dict(width=512,heads=4,blocks=3,inner=2048,hidden=[1024,512,256,128],
    dropout=.1,batch=512,epochs=24,lr=.0003,decay=.01,step='cosine',clip=1.,
    objective='system-balanced binary cross entropy',dtype='TF32 matmul training; full float32 prediction',
    train='fresh per fold, no validation or hyperparameter search',created_utc='2026-12-28')
def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def saved(p,x):
    p.write_text(json.dumps(x,ensure_ascii=False,indent=1),encoding='utf8')
def verified(name):
    path=A/(name+'.dat')
    assert sha(path)==read(A/(name+'.json'))['sha256']
    return path

def fetch():
    """Download public text/CSV resources at the audited commit, never import archived code."""
    from .access import get
    rev='457b4d4835737ecbe4dd33e53174bd818bd82143'
    base=f'https://raw.githubusercontent.com/anthony-wang/CrabNet/{rev}/'
    get(('M08',f'https://api.github.com/repos/anthony-wang/CrabNet/git/trees/{rev}?recursive=1'))
    assert read(verified('M08'))['sha']==rev
    names={'M08-code.txt':'crabnet/kingcrab.py','M08-license':'LICENSE.md',
           'M08-mat2vec':'data/element_properties/mat2vec.csv','M08-glass.csv':'data/matbench/glass.csv'}
    for j in range(5):
        names[f'M08-pub{j}']=f'publication_predictions/mat2vec_matbench__predictions/glass_test_output_cv{j}.csv'
        for part in ('train','test','val'):
            names[f'M08-{part}{j}.csv']=f'data/matbench_cv/glass/{part}{j}.csv'
    for k,filename in names.items():get((k,base+filename))

def prepare():
    import pandas as pd
    z=pd.read_parquet(D/'analysis.parquet').query('source=="D01" and track=="meltspin"')
    assert z.obs_id.is_unique and z.system.map(lambda s:s.count('-')==2).all()
    assert np.array_equal(z.low,z.high) and set(z.low)=={0,1}
    z[['obs_id','system','at_frac','low','seen','screened']].to_csv(D/'M08_input.csv',index=False)
    splits=read(PLAN)
    assert len(splits)==15
    for seed in {r['seed'] for r in splits}:
        tests=[u for row in splits if row['seed']==seed for u in row['test']]
        assert sorted(tests)==sorted(z.obs_id)
    meta={'config':CONFIG,'sha256':{str(p):sha(p) for p in (PLAN,D/'M08_input.csv',verified('M08-mat2vec'))}}
    saved(D/'M08_fixed.json',meta)
    print('Prepared',len(z),z.system.nunique(),len(splits))

def train():
    import torch
    from torch import nn
    from torch.nn import functional as F
    meta=read(D/'M08_fixed.json')
    assert meta['config']==CONFIG and all(sha(Path(p))==h for p,h in meta['sha256'].items())
    assert torch.cuda.is_available()
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.backends.cuda.matmul.allow_tf32=True
    torch.backends.cudnn.allow_tf32=True
    config=CONFIG
    with verified('M08-mat2vec').open() as f:
        it=csv.reader(f)
        header=next(it)
        assert len(header)==201
        vec={r[0]:np.array(r[1:],dtype='float32') for r in it}
    with (D/'M08_input.csv').open() as f:
        raw=list(csv.DictReader(f))
    data={r['obs_id']:r for r in raw}
    fr=[dict(sorted(json.loads(r['at_frac']).items())) for r in raw]
    assert all(len(x)==3 and min(x.values())>0 and abs(sum(x.values())-1)<1e-10 for x in fr)
    emb=torch.tensor(np.array([[vec[k] for k in c] for c in fr]),device='cuda')
    fractions=torch.tensor([list(c.values()) for c in fr],device='cuda',dtype=torch.float32)
    width=config['width'];half=width//2
    def encode(x):
        q=(5000*x.clamp(1/5000,1)).round()-1
        arg=q.unsqueeze(2)/(50**(2*torch.arange(half,device=x.device)/half))
        arg[:,:,0::2]=torch.sin(arg[:,:,0::2]);arg[:,:,1::2]=torch.cos(arg[:,:,1::2])
        return arg
    linear=encode(fractions);logarithmic=encode(.0025*fractions.log2().square())
    class CrabNet(nn.Module):
        """CrabNet composition encoder and Roost head specialized to three nonzero elements."""
        def __init__(self):
            super().__init__()
            self.projection=nn.Linear(200,width)
            self.scales=nn.Parameter(torch.ones(3))
            self.attention=nn.TransformerEncoder(nn.TransformerEncoderLayer(
                width,config['heads'],dim_feedforward=config['inner'],dropout=config['dropout'],
                batch_first=True),config['blocks'],enable_nested_tensor=False)
            dims=[width]+config['hidden']
            self.hidden=nn.ModuleList([nn.Linear(i,j) for i,j in zip(dims,dims[1:])])
            self.skip=nn.ModuleList([nn.Linear(i,j,bias=False) for i,j in zip(dims,dims[1:])])
            self.out=nn.Linear(dims[-1],3)
        def forward(self,tokens,frac,logfrac):
            a,b,c=self.scales.unbind()
            position=torch.cat((frac*(2**((1-b)**2)),logfrac*(2**((1-c)**2))),dim=2)
            x=self.attention(self.projection(tokens)*(2**a)+position)
            for h,s in zip(self.hidden,self.skip):
                x=F.leaky_relu(h(x))+s(x)
            main,aux,gate=self.out(x).mean(dim=1).unbind(1)
            return main*gate.sigmoid()
    index={k:j for j,k in enumerate(data)}
    splits=read(PLAN)
    performance=[]
    outname=D/'M08_grouped_folds.csv'
    with outname.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['seed','fold','obs_id','probability'])
        for split in splits:
            start=time.monotonic()
            seed=split['seed'];j=split['fold']
            torch.manual_seed(seed)
            tr,te=split['train'],split['test']
            assert set(tr).isdisjoint(te) and set(tr+te)==set(data) and len(tr)+len(te)==len(data)
            counts=Counter(data[k]['system'] for k in tr)
            assert set(counts).isdisjoint(data[k]['system'] for k in te)
            # Only labels selected by the registered train list enter this fit.
            y=torch.tensor([float(data[k]['low']) for k in tr],device='cuda')
            weights=torch.tensor([len(tr)/len(counts)/counts[data[k]['system']] for k in tr],device='cuda')
            idx=torch.tensor([index[k] for k in tr],device='cuda')
            test=torch.tensor([index[k] for k in te],device='cuda')
            torch.backends.cuda.matmul.allow_tf32=True
            model=CrabNet().cuda()
            optimizer=torch.optim.AdamW(model.parameters(),lr=config['lr'],weight_decay=config['decay'],fused=True)
            sched=torch.optim.lr_scheduler.CosineAnnealingLR(optimizer,T_max=config['epochs'])
            for epoch in range(config['epochs']):
                model.train()
                for ix in torch.randperm(len(tr),device='cuda').split(config['batch']):
                    ii=idx[ix]
                    optimizer.zero_grad(set_to_none=True)
                    logits=model(emb[ii],linear[ii],logarithmic[ii])
                    loss=F.binary_cross_entropy_with_logits(logits,y[ix],weight=weights[ix])
                    loss.backward()
                    torch.nn.utils.clip_grad_norm_(model.parameters(),config['clip'])
                    optimizer.step()
                sched.step()
            model.eval()
            torch.backends.cuda.matmul.allow_tf32=False
            with torch.no_grad():
                a,b,c=emb[test],linear[test],logarithmic[test]
                p=model(a,b,c).sigmoid()
                pv=model(a.flip(1),b.flip(1),c.flip(1)).sigmoid()
                err=float((p-pv).abs().max())
                pred=p.cpu().numpy()
            assert np.isfinite(pred).all() and err<1e-4
            for key,val in zip(te,pred):w.writerow([seed,j,key,float(val)])
            f.flush()
            performance.append(dict(seed=seed,fold=j,n_train=len(tr),systems_train=len(counts),n_test=len(te),
                   seconds=time.monotonic()-start,permutation_error=err,parameters=sum(p.numel() for p in model.parameters())))
            saved(D/'M08_cuda.json',dict(torch=torch.__version__,python=sys.version,cuda=torch.version.cuda,
                 device=torch.cuda.get_device_name(0),peak_allocated=torch.cuda.max_memory_allocated(),folds=performance))
            print(performance[-1],flush=True)
            del model,optimizer,sched

def combine():
    import pandas as pd
    from sklearn.metrics import roc_auc_score,balanced_accuracy_score,average_precision_score
    s=read(PLAN);config=read(D/'M08_fixed.json')
    assert config['config']==CONFIG and all(sha(Path(p))==v for p,v in config['sha256'].items())
    a=pd.read_csv(D/'M08_grouped_folds.csv')
    assert len(read(D/'M08_cuda.json')['folds'])==15
    assert not a.duplicated(['seed','obs_id']).any() and a.groupby('obs_id').size().eq(3).all()
    for f in s:
        ids=a.loc[(a.seed==f['seed']) & (a.fold==f['fold']),'obs_id']
        assert sorted(ids)==sorted(f['test'])
    m=a.groupby('obs_id').probability.mean().to_frame('CrabNet')
    assert m.CrabNet.between(0,1).all() and m.index.is_unique
    m.to_parquet(D/'crab.parquet')
    d=pd.read_csv(D/'M08_input.csv').set_index('obs_id').join(m,validate='one_to_one')
    assert not d.CrabNet.isna().any()
    rows=[]
    for system,g in d.groupby('system'):
        y=g.low;p=g.CrabNet
        rows.append(dict(system=system,n=len(g),seen=g.seen.iat[0],screened=g.screened.iat[0],positive=int(y.sum()),
                 auc=roc_auc_score(y,p) if y.nunique()==2 else np.nan,
                 AP=average_precision_score(y,p) if y.nunique()==2 else np.nan,
                 BA=balanced_accuracy_score(y,p>.5) if y.nunique()==2 else np.nan))
    metrics=pd.DataFrame(rows)
    metrics.to_csv(D/'M08_grouped_systems.csv',index=False)
    print('OOF',m.shape,'systems',len(metrics))
    for name,g in [('all',metrics),('new',metrics[~metrics.seen]),('unscreened',metrics[~metrics.seen&~metrics.screened])]:
        print(name,len(g),g.auc.count(),g.auc.mean())

def archive():
    from .data import parse
    from fractions import Fraction
    from sklearn.model_selection import KFold
    from sklearn.metrics import roc_auc_score,balanced_accuracy_score
    import pandas as pd
    def key(formula):
        c={k:Fraction(str(a)) for k,a in parse(formula).items() if a>0}
        return '|'.join(f'{k}={v/sum(c.values())}' for k,v in sorted(c.items()))
    official=pd.read_parquet(D/'matbench_oof.parquet')[['obs_id','composition','fold','gfa']]
    official['key']=official.composition.map(key)
    official=official.rename(columns={'fold':'official_fold'})
    source=pd.read_csv(verified('M08-glass.csv'))
    source['key']=source.formula.map(key)
    assert source.key.equals(official.key) and (source.target==official.gfa).all()
    assert source.key.is_unique
    allkeys=set(official.key)
    fold_scores=[];predictions=[]
    for j,(_,test_idx) in enumerate(KFold(5,shuffle=True,random_state=18012019).split(source)):
        parts={}
        for part in ['test','train','val']:
            rows=pd.read_csv(verified(f'M08-{part}{j}.csv'))
            rows['key']=rows.formula.map(key)
            rows=rows.merge(official,on='key',how='left',validate='one_to_one')
            assert rows.obs_id.notna().all() and (rows.target==rows.gfa).all()
            parts[part]=rows
        published=pd.read_csv(verified(f'M08-pub{j}'))
        published['key']=published.formula.map(key)
        test=parts['test'];train=parts['train'];val=parts['val']
        assert len(test)+len(train)+len(val)==len(official)
        assert set(test.key)|set(train.key)|set(val.key)==allkeys
        assert set(published.key)<=set(test.key)
        test=test.merge(published.drop(columns='formula'),on='key',how='left',validate='one_to_one')
        test['M08_fold']=j
        test['source_row']=np.arange(len(test))+2
        good=test[test.predicted.notna()]
        assert (good.actual==good.gfa).all()
        fold_scores.append(dict(fold=j,train=len(train),val=len(val),test=len(test),archived=len(good),
                 official_same_id=int((test.official_fold==j).sum()),kfold_same_id=len(set(test.key)&set(source.iloc[test_idx].key)),
                 missing_predictions=int(test.predicted.isna().sum()),out_of_probability_range=int((~good.predicted.between(0,1)).sum()),
                 score_auc=roc_auc_score(good.gfa,good.predicted),
                 BA=balanced_accuracy_score(good.gfa,good.predicted>.5)))
        predictions.append(test)
    table=pd.concat(predictions,ignore_index=True)
    assert table.obs_id.is_unique and set(table.obs_id)==set(official.obs_id)
    table.sort_values('obs_id').to_csv(D/'M08_matbench_id.csv',index=False)
    pd.crosstab(table.M08_fold,table.official_fold).to_csv(D/'M08_matbench_matrix.csv')
    summary=pd.DataFrame(fold_scores)
    summary.to_csv(D/'M08_archive_summary.csv',index=False)
    print(summary.to_string(index=False));print(summary.mean())
    print(table.loc[table.predicted.isna(),['obs_id','composition','M08_fold']])
    tree=read(verified('M08'))
    blob={row['path']:row['sha'] for row in tree['tree'] if row['type']=='blob'}
    rec=[]
    for path in sorted(A.glob('M08-*.json')):
        r=read(path)
        filename=r['requested'].split(tree['sha']+'/')[-1]
        content=verified(r['id']).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(content)).encode()+b'\x00'+content).hexdigest()==blob[filename]
        rec.append(dict(**r,commit=tree['sha'],git_blob=blob[filename],rights='MIT repository, source data licenses not inferred'))
    pd.DataFrame(rec).to_csv(D/'M08_sources.csv',index=False)

if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='train':train()
    elif sys.argv[1]=='fetch':fetch()
    elif sys.argv[1]=='archive':archive()
    elif sys.argv[1]=='combine':combine()
    else:raise SystemExit('use fetch, prepare, train, archive or combine')
