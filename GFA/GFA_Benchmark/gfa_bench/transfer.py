from .ml import *
from .metrics import top,pairs,win
import itertools
def run():
    allg=pd.read_parquet('data/analysis.parquet')
    d=allg[allg.track.isin(['meltspin','D01_sputter','sputter'])].reset_index(drop=True)
    mat=matrix(d,pd.read_parquet('data/physics.parquet'))
    y=d.low.to_numpy();s=d.system.to_numpy();tr=d.track.to_numpy()
    pred=pd.DataFrame(index=d.obs_id)
    details=[];blocks=[];count={};cache={}
    def solve(what,a,b,model='Linear',repeat=False):
        if not len(b):return
        if len(a):
            assert not set(d.composition_id.iloc[a]).intersection(d.composition_id.iloc[b])
            if 'known' not in what:assert not set(s[a]).intersection(s[b])
        seeds=SEEDS if repeat else SEEDS[:1]
        k=hashlib.sha256(a.tobytes()).hexdigest()[:24]
        if k not in cache:cache[k]=d.obs_id.iloc[a].tolist()
        blocks.append(dict(name=what,model=model,train_key=k,test=d.obs_id.iloc[b].tolist(),seeds=seeds))
        x=mat['M'] if model=='RF' else mat['F']
        score=np.mean([fit_one(model,x[a],x[b],y[a],s[a],seed,True) for seed in seeds],axis=0)
        if what not in count:count[what]=[np.zeros(len(d)),np.zeros(len(d))]
        count[what][0][b]+=score;count[what][1][b]+=1
        details.append(dict(protocol=what,n_train=len(a),train_systems=len(np.unique(s[a])),test_systems=len(np.unique(s[b])),n_test=len(b),key=k))
    for source in ['meltspin','D01_sputter','sputter']:
        A=np.flatnonzero(tr==source)
        for target in ['meltspin','D01_sputter','sputter']:
            if source==target:continue
            B=np.flatnonzero(tr==target)
            mask=np.isin(s[B],s[A])
            for subtype,sel in [('novel',~mask),('known',mask)]:
                b=B[sel]
                if not len(b):continue
                a=A[~d.composition_id.iloc[A].isin(d.composition_id.iloc[b]).to_numpy()]
                solve('transfer_'+source+'_to_'+target+'_'+subtype,a,b,'RF',True)
            a=A[~np.isin(s[A],s[B])]
            solve('transfer_'+source+'_to_'+target+'_strict',a,B,'Linear')
        print('transfer',source,flush=True)
    for track in ['meltspin','D01_sputter','sputter']:
        sub=d[d.track==track];S={s:set(s.split('-')) for s in sub.system.unique()}
        for key in ['element','pair','allpairs']:
            n={'element':1,'pair':2,'allpairs':3}[key]
            allparts=sorted(set(p for name in S for p in combinations(sorted(S[name]),n)))
            for p in allparts:
                f={k for k in S if set(p)<=S[k]}
                exclude={k for k in S if len(S[k]&set(p))>=min(2,n)}
                a=sub.index[~sub.system.isin(exclude)].to_numpy()
                b=sub.index[sub.system.isin(f)].to_numpy()
                solve('strict_'+key,a,b)
        for info in foldsets(sub.reset_index(drop=True),track):
            if info['seed']!=SEEDS[0]:continue
            a,b=[sub.index[info[q]].to_numpy() for q in ['train','test']]
            dist=np.empty(len(a))
            for i in range(0,len(a),400):dist[i:i+400]=50*cdist(mat['F'][a[i:i+400]],mat['F'][b],metric='cityblock').min(1)
            for eps in [0,.5,1,2]:solve('neighbor_'+str(eps),a[dist>eps+1e-9],b)
        print('strict',track,flush=True)
    for what,(v,n) in count.items():pred[what]=np.divide(v,n,out=np.full(len(d),np.nan),where=n>0)
    pred.to_parquet('data/transfer.parquet')
    import gzip
    with gzip.open('splits/strict.json.gz','wt',encoding='utf8') as f:json.dump(dict(train=cache,folds=blocks),f)
    save(details,'data/train_sizes.csv')
def refine():
    d=pd.read_parquet('data/analysis.parquet')
    ph=pd.read_parquet('data/physics.parquet')
    rows=[]
    for (t,s,ser),g in d.groupby(['track','system','series_id']):
        if len(g)<5 or not g.low.eq(g.high).all():continue
        x=g[['x1','x2','x3']].to_numpy()
        y=g.low.to_numpy()
        for k in [3,5]:
            if len(g)<k+2:continue
            for rep in range(3):
                init=np.random.default_rng(SEEDS[rep]).integers(len(g))
                a=[init]
                for _ in range(k-1):a.append(int(np.argmax(cdist(x,x[a],'cityblock').min(1))))
                b=np.setdiff1d(np.arange(len(g)),a)
                dists=cdist(x[b],x[a],'cityblock')
                scores={'nearest':y[a][dists.argmin(1)],'IDW':(1/dists)@y[a]/(1/dists).sum(1)}
                scores.update({m:ph.loc[g.obs_id.iloc[b],m].to_numpy() for m in ['W','negP','negMax']})
                for m,z in scores.items():
                    if not np.isfinite(z).all():continue
                    leaders=y[b]==y[b].max()
                    if g.target.iat[0]=='AM' and not y[b].max():leaders[:]=False
                    rows.append(dict(track=t,series=ser,system=s,k=k,rep=rep,initial='|'.join(g.obs_id.iloc[a]),method=m,hit2=top(z,2,leaders),remaining=len(b)))
    save(rows,'data/few_shot.csv')
if __name__=='__main__':run();refine()
