"""Held-out reliability of the conditional Xiong classifier. Standard library only."""
import math,hashlib
from statistics import fmean
from collections import Counter

SHAS={'blocked_fits':'93FD5509F8D2D5B78DB6C36FF222CB78BBB8F30A677296504EDE98FC7998866E',
'blocked':'D047572CD8EA6E40A76C9B4EDEFA1DF416F72C187C1E94C46E46F9137CB19B57',
'design':'D4711C900D2E98656C8A0007C5A13308122D850B48327DEE03C8C04C4664F559',
'strict_fits':'CD8780788B0815E209186C8523D888E2C8C170A2B8A8567FC1F639182C5ACD87',
'strict':'FBB9A60A848DC9263BF1C3A13D4D22849CB785B89CF5B96765128481DB2FC9DC'}
ORIG=(20261228,20261229,20261230)
TRIPLES=[tuple(range(j,j+3)) for j in range(20261801,20261831,3)]
BINS=(0,.01,.05,.1,.2,.5,1)
def check(x,k):
    if not x:raise ValueError(k)
def same(a,b):check(math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12),(a,b))
def metrics(y,p):
    pos=[z for a,z in zip(y,p) if a]
    neg=[z for a,z in zip(y,p) if not a]
    check(all(0<z<1 for z in p),'probabilities')
    loss=fmean(-math.log(z) if a else -math.log1p(-z) for a,z in zip(y,p))
    brier=fmean((a-z)**2 for a,z in zip(y,p))
    same(brier,fmean(z*z for z in p)+fmean(y)-2*fmean(a*z for a,z in zip(y,p)))
    freq,mu=fmean(y),fmean(p)
    var=fmean((z-mu)**2 for z in p)
    cov=fmean((z-mu)*(a-freq) for a,z in zip(y,p))
    constant=freq*(1-freq)+(mu-freq)**2
    same(constant,fmean((a-mu)**2 for a in y))
    same(brier,constant+var-2*cov)
    auc=fmean((x>z)+.5*(x==z) for x in pos for z in neg) if pos and neg else None
    return dict(n=len(y),positive=sum(y),frequency=fmean(y),mean_p=fmean(p),bias=fmean(p)-fmean(y),
                brier=brier,logloss=loss,auc=auc,tp=sum(z>=.5 for z in pos),fp=sum(z>=.5 for z in neg),
                flat_brier=constant,probability_variance=var,assignment_gain=2*cov,within_gain=constant-brier)
def evaluate(root,here,tab,lab,by,ref,threshold,read,interval):
    for name,sha in SHAS.items():
        check(hashlib.sha256((here/(name+'.csv')).read_bytes()).hexdigest().upper()==sha,name)
    design={r['obs_id']:r for r in read(here/'design.csv')}
    features=['mean_Rm','spread_Eea','mean_Hf','entropy']
    folds={r['fold']:r for r in read(root/'seeds/splits.csv')}
    source={s:lab[ids[0]]['source_group'] for s,ids in by.items()}
    groups=sorted(set(source.values()))
    target={i:int(float(r['low'])>=5) for i,r in lab.items()}
    check(all(float(r['low'])>=1 and float(r['low'])==float(r['high']) for r in lab.values()),'conditional domain')
    check(len(target)==120 and sum(target.values())==9 and len(groups)==7,'R9')
    def pooled(d):
        return [fmean(d[s] for s in by if source[s]==g) for g in groups]
    for v in ('strict','blocked'):
        raw={r['obs_id']:r for r in read(here/(v+'.csv'))}
        fits={r['fold']:r for r in read(here/(v+'_fits.csv'))}
        check(set(raw)==set(lab)==set(design),'IDs')
        seen={}
        for i,r in raw.items():
            f=r['fold'];fit=fits[f];split=folds[f]
            t=fit['train_ids'].split()
            check(set(t)<=set(split['train_ids'].split()) and i in split['test_ids'].split(),f)
            row=ref[v,'X21_C',i]
            check(row['fold']==f and row['train_hash']==fit['train_hash'] and len(t)==int(row['n_train'])==int(fit['n_train']),i)
            same(fit['row_rate'],int(fit['n_positive'])/len(t))
            if v=='strict':
                check(set(t)==set(split['train_ids'].split()),f)
                lines='\n'.join(f"{j}|{float(lab[j]['low']):.17g}" for j in t)
                check(hashlib.sha256(lines.encode()).hexdigest()==fit['train_hash'],f)
                for k in ('system','source_group','key','series_id'):
                    check(lab[i][k] not in {lab[j][k] for j in t},(k,i))
                same(fit['n_positive'],sum(target[j] for j in t))
                train_systems={lab[j]['system'] for j in t}
                same(fit['system_rate'],fmean(fmean(target[j] for j in t if lab[j]['system']==s) for s in train_systems))
                ranges={k:[float(design[j][k]) for j in t] for k in features}
                outside=[k for k,a in ranges.items() if float(design[i][k])<min(a)-1e-12 or float(design[i][k])>max(a)+1e-12]
                check(outside==r['outside'].split(),i)
            signature=(f,r['leaf_group'])
            vals=tuple(float(r[str(j)]) for j in ORIG)
            check(seen.setdefault(signature,vals)==vals,'inconsistent leaves')
            same(row['p_ge5'],fmean(vals));same(row['score'],fmean(vals))
        truth=[target[i] for i in lab]
        for rep,seeds in enumerate([ORIG,*TRIPLES]):
            p={i:fmean(float(r[str(j)]) for j in seeds) for i,r in raw.items()}
            forecasts={'X21_C':p}
            if rep==0:
                for name in ('row_rate','system_rate'):
                    forecasts[name]={i:float(fits[r['fold']][name]) for i,r in raw.items()}
            by_model={}
            for m,pred in forecasts.items():
                meta=dict(variant=v,model=m,rep=rep,seeds=' '.join(map(str,seeds)) if m=='X21_C' else '')
                totals=metrics(truth,list(map(pred.get,lab)))
                scores={}
                for s,ids in by.items():
                    ys=[target[i] for i in ids];ps=[pred[i] for i in ids]
                    z=metrics(ys,ps);scores[s]=z
                    tab['systems'].append(dict(**meta,system=s,**z,min_p=min(ps),max_p=max(ps),n_scores=len(set(ps)),
                        outside=sum(bool(raw[i]['outside']) for i in ids) if m=='X21_C' else None,
                        leaf_groups=len({raw[i]['leaf_group'] for i in ids}) if not rep and m=='X21_C' else None))
                by_model[m]=scores
                for k in ('tp','fp','n','positive'):same(totals[k],sum(r[k] for r in scores.values()))
                if m=='X21_C' and rep==0:
                    for k in ('tp','fp'):same(totals[k],threshold[v,m][k])
                    same(totals['brier'],threshold[v,m]['brier_micro'])
                macro={}
                for k in ('brier','logloss','bias','frequency','mean_p','flat_brier','within_gain','assignment_gain'):
                    values={s:r[k] for s,r in scores.items()}
                    macro[k+'_system']=fmean(values.values())
                    macro[k+'_source']=fmean(pooled(values))
                macro['auc_eligible_systems']=fmean(r['auc'] for r in scores.values() if r['auc'] is not None)
                tab['probability'].append(dict(**meta,**totals,**macro))
                if rep==0:
                    bins=0;reconstructed=0
                    for left,right in zip(BINS,BINS[1:]):
                        ids=[i for i in lab if left<=pred[i]<right]
                        if not ids:continue
                        z=metrics([target[i] for i in ids],[pred[i] for i in ids])
                        bins+=len(ids);reconstructed+=len(ids)*z['brier']
                        tab['reliability'].append(dict(variant=v,model=m,lower=left,upper_exclusive=right,
                              n=len(ids),systems=len({lab[i]['system'] for i in ids}),positive=z['positive'],
                              observed=z['frequency'],predicted=z['mean_p'],bias=z['bias'],brier=z['brier']))
                    check(bins==len(lab),'bins');same(reconstructed/bins,totals['brier'])
            if rep==0:
                for base in ('row_rate','system_rate'):
                    for k in ('brier','logloss'):
                        d={s:by_model[base][s][k]-by_model['X21_C'][s][k] for s in by}
                        for weight,x in [('system',list(d.values())),('source',pooled(d))]:
                            lo,hi=interval(tuple(sorted(x)))
                            omitted=[fmean(x[:j]+x[j+1:]) for j in range(len(x))]
                            tab['paired'].append(dict(variant=v,baseline=base,metric=k,weight=weight,gain=fmean(x),
                                 wins=sum(a>1e-12 for a in x),ties=sum(abs(a)<=1e-12 for a in x),
                                 losses=sum(a< -1e-12 for a in x),lo=lo,hi=hi,omit_min=min(omitted),omit_max=max(omitted)))
    ward=read(root/'results/classifier.csv')
    check({r['obs_id'] for r in ward}==set(lab) and len(ward)==len(lab),'Ward panel')
    for s,ids in by.items():
        part=[r for r in ward if r['obs_id'] in ids]
        for row in part:
            probs={k:float(row['p_'+k]) for k in ('BMG','Ribbon','None')}
            same(sum(probs.values()),1)
            check(max(probs,key=probs.get)==row['gfa'],'Ward class')
        counts=Counter(r['gfa'] for r in part)
        tab['ward_classes'].append(dict(system=s,n=len(part),BMG=counts['BMG'],Ribbon=counts['Ribbon'],
                                        no_glass=counts['None'],mean_BMG=fmean(float(r['p_BMG']) for r in part)))
