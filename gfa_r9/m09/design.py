"""Frozen R9 folds. Plan all substitutions without consulting the test responses."""
from collections import defaultdict
from hashlib import sha256
from statistics import fmean
from pathlib import Path
import csv,io

HERE=Path(__file__).resolve().parent
SEEDS=(20261228,20261229,20261230)
N=48
def ensure(ok,context):
    if not ok:raise ValueError(context)
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dump(path,rows,verify=False):
    f=io.StringIO()
    out=csv.DictWriter(f,rows[0],lineterminator='\n');out.writeheader();out.writerows(rows)
    if verify:ensure(f.getvalue().encode()==path.read_bytes(),path)
    else:
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_bytes(f.getvalue().encode())
def sha(t):return sha256(t.encode()).hexdigest()
def digest(tr):return sha('\n'.join(f"{r['obs_id']}|{float(r['low']):.17g}" for r in tr))

def plans(root,external=None):
    lab=read(root/'results/labels.csv')
    splits={r['fold']:r for r in read(root/'seeds/splits.csv')}
    members={(r['variant'],r['system'],r['model']):r for r in read(root/'chemistry/inputs/memberships.csv')}
    for v,pool in [('strict',lab),('blocked',external)]:
        if not pool:continue
        for s in sorted({r['system'] for r in lab}):
            test=[r for r in lab if r['system']==s]
            fold=splits[s if v=='strict' else 'blocked']
            ids=set(fold['train_ids'].split())
            tr=[r for r in pool if r['obs_id'] in ids]
            ensure(len(tr)==len(ids)==int(fold['n_train']),'ids')
            for k in ('obs_id','key','source_group','system'):
                ensure(not {r[k] for r in test}&{r[k] for r in tr},(s,k))
            target=set(s.split('-'))
            ensure(all(len(t['system'].split('-'))==3 and not target<=set(t['system'].split('-')) for t in tr),s)
            near=[r for r in tr if len(target&set(r['system'].split('-')))==2]
            pr=[r for r in tr if r not in near]
            for model,a in [('M09_RF16',tr),('M09_RF16_pruned',pr)]:
                m=members[v,s,model]
                ensure(digest(a)==m['train_hash'] and len(a)==int(m['n_train']),(s,model))
            if not near:continue
            protected={r['source_group'] for r in tr if float(r['low'])>=5}
            eligible=[i for i,r in enumerate(pr) if r['source_group'] not in protected]
            ensure(all(a['source_group'] not in protected for a in near),'protected donor')
            base=digest(tr)
            def plan(mode,rep,sample):
                ids=[r['obs_id'] for r in sample]
                ensure(len(set(ids))==len(sample) and set(ids)<=set(fold['train_ids'].split()),'sample')
                ensure(all(r in sample for r in pr if r['source_group'] in protected),'high sources')
                if mode!='full':
                    ensure(len(sample)==len(pr),'size')
                    ensure(all(r==sample[i] for i,r in enumerate(pr) if i not in eligible),'locked')
                if mode.startswith('match'):
                    ensure([r['low'] for r in sample]==[r['low'] for r in pr],'fixed labels')
                if mode=='match_source':
                    ensure([r['source_group'] for r in sample]==[r['source_group'] for r in pr],'fixed sources')
                meta=dict(variant=v,system=s,mode=mode,rep=rep,train_hash=digest(sample),n=len(sample),
                          locked=len(pr)-len(eligible),neighbors=sum(r in near for r in sample),
                          sources=len({r['source_group'] for r in sample}),
                          train_mean=fmean(float(r['low']) for r in sample))
                return meta,ids,[r['obs_id'] for r in test]
            yield plan('full',0,tr)
            yield plan('pruned',0,pr)
            for rep in range(1,N+1):
                # The same input fold has the same permutation for its two Laws test systems.
                def order(seq,label):
                    return sorted(seq,key=lambda i:sha(f'R9-v1/{base}/{rep}/{label}/{i}'))
                def switches(group):
                    left=defaultdict(list);right=defaultdict(list)
                    for i in order(eligible,'left'):left[group(pr[i])].append(i)
                    for j in order(range(len(near)),'right'):right[group(near[j])].append(j)
                    pairs=[pair for k in left for pair in zip(left[k],right[k])]
                    ensure(len(pairs)==sum(min(len(left[k]),len(right[k])) for k in left),'maximum match')
                    return order(pairs,'pairs')
                def swap(pairs):
                    sample=pr[:]
                    for i,j in pairs:sample[i]=near[j]
                    return sample
                pairs=switches(lambda r:r['low'])
                k=len(pairs)
                ensure(k>0,'no matches')
                for tag,div in [('match25',4),('match50',2),('match100',1)]:
                    yield plan(tag,rep,swap(pairs[:(k+div-1)//div]))
                # Take the same slots and number of replacements, dropping only the donor label constraint.
                free=list(zip([i for i,j in pairs],order(range(len(near)),'free')))
                yield plan('free',rep,swap(free))
                pool_low=[a for a in tr if a['source_group'] not in protected]
                mixed=pr[:]
                for i,j in zip(eligible,order(range(len(pool_low)),'mix')):mixed[i]=pool_low[j]
                yield plan('mixed',rep,mixed)
                same=switches(lambda r:(r['low'],r['source_group']))
                if same:yield plan('match_source',rep,swap(same))
