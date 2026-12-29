"""Exhaustive Ward triplets on fixed R9 scores. Standard library only, Python 3.10+."""
import argparse
import csv
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean, pstdev

HERE = Path(__file__).resolve().parent
VARIANTS = ('strict', 'blocked')
SEEDS = tuple(range(20261301, 20261331))
TRIPLES = tuple(itertools.combinations(SEEDS, 3))
DISJOINT = {SEEDS[i:i+3]:f'T{i//3+1:02d}' for i in range(0, len(SEEDS), 3)}
DIRECTION = {'C':1, 'hit2':1, 'mae':-1, 'regret2':-1}
TOL = 1e-9
EPS = 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def keyed(path, keys):
    data = {}
    for r in read(path):
        k = tuple(r[t] for t in keys)
        require(k not in data, (path, 'duplicate key', k))
        data[k] = r
    return data


def table(path, rows, write):
    if write:
        with path.open('w', encoding='utf8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
            writer.writeheader()
            writer.writerows({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()} for r in rows)
    stored = read(path)
    require(len(stored)==len(rows), (path,'number of rows'))
    for n,(r,s) in enumerate(zip(rows,stored),2):
        require(r.keys()==s.keys(), (path,'columns'))
        for k,v in r.items():
            ok = math.isclose(float(s[k]),v,rel_tol=6e-12,abs_tol=2e-13) if isinstance(v,float) else str(v)==s[k]
            require(ok, (path,n,k,v,s[k]))


def data(root):
    labels = keyed(root/'results/labels.csv', ['obs_id'])
    rows = {k[0]:v for k,v in labels.items()}
    ids = sorted(rows)
    require(len(ids)==120, 'Expected R9 with 120 observations')
    groups = defaultdict(list)
    outcomes = []
    for j,key in enumerate(ids):
        r = rows[key]
        require(r['units']=='mm' and float(r['low'])==float(r['high'])>0, key)
        groups[r['system']].append(j)
        outcomes.append(float(r['low']))
    require(len(groups)==9, 'Nine systems expected')
    tests = []
    for system,indices in sorted(groups.items()):
        require(len({rows[ids[i]]['series_id'] for i in indices})==1, 'One R9 series per system required')
        pairs = [(i,j) for i in indices for j in indices if outcomes[i]<outcomes[j]]
        require(len(indices)>=2 and pairs, system)
        tests.append((indices,pairs,max(outcomes[i] for i in indices)))
    require(sum(len(p) for _,p,_ in tests)==641, '641 informative pairs expected')
    raw = keyed(root/'seeds/ward_predictions.csv', ['variant','seed','obs_id'])
    require(len(raw)==2*31*len(ids), 'Unexpected input row count')
    pred = {}
    for var in VARIANTS:
        pred[var] = {}
        for seed in (*SEEDS,20261228):
            scores = []
            for i in ids:
                r = raw[var,str(seed),i]
                label = rows[i]
                require(r['system']==label['system'] and r['series']==label['series_id']
                        and r['source_group']==label['source_group']
                        and r['fold']==(label['system'] if var=='strict' else 'blocked')
                        and float(r['observed_mm'])==float(label['low']), (var,seed,i))
                scores.append(float(r['score']))
            require(all(map(math.isfinite,scores)), (var,seed))
            if seed in SEEDS:
                pred[var][seed] = scores
    return tests,outcomes,pred


def evaluate(y,tests,p):
    values = []
    for ids,pairs,maximum in tests:
        right = 0
        tied = 0
        for i,j in pairs:
            diff = p[j]-p[i]
            if diff>TOL:
                right += 1
            elif diff>=-TOL:
                tied += 1
        concordance = (right+0.5*tied)/len(pairs)
        cutoff = sorted((p[i] for i in ids),reverse=True)[1]
        fixed = [i for i in ids if p[i]>cutoff+TOL]
        tied_ids = [i for i in ids if abs(p[i]-cutoff)<=TOL]
        # Every admissible choice of tied boundary positions has equal weight.
        winners = [max(y[i] for i in (*fixed,*choice))
                   for choice in itertools.combinations(tied_ids,2-len(fixed))]
        hit = winners.count(maximum)/len(winners)
        regret = maximum-fmean(winners)
        mae = fmean(abs(y[i]-p[i]) for i in ids)
        values.append((concordance,hit,mae,regret))
    return dict(zip(DIRECTION,(fmean(col) for col in zip(*values))))


def quantile(ordered,q):
    x = (len(ordered)-1)*q
    i = int(x)
    return ordered[i]+(x-i)*(ordered[math.ceil(x)]-ordered[i])


def run(root,write):
    require(len(TRIPLES)==math.comb(30,3)==4060 and len(DISJOINT)==10, 'Triplet count')
    counts = Counter(itertools.chain.from_iterable(TRIPLES))
    require(set(counts)==set(SEEDS) and set(counts.values())=={406}, 'Equal participation')
    tests,y,pred = data(root)
    published = keyed(root/'results/summary.csv', ['variant','model_id'])
    seed_metrics = keyed(root/'seeds/metrics.csv', ['variant','model_id'])
    all_rows = {t:dict(seed1=t[0],seed2=t[1],seed3=t[2],group=DISJOINT.get(t,'')) for t in TRIPLES}
    distribution,comparison,checks = [],[],[]

    def compare(var,name,result):
        saved = seed_metrics[var,name]
        errors = {key:abs(result[key]-float(saved[key])) for key in DIRECTION}
        require(max(errors.values())<=EPS, (var,name,errors))
        checks.append(dict(variant=var,model_id=name,**{'abs_'+k:v for k,v in errors.items()}))

    for var in VARIANTS:
        data_rows = pred[var]
        mean30 = [fmean(col) for col in zip(*data_rows.values())]
        reference = {'mean30':evaluate(y,tests,mean30)}
        for source,model in [('H','H'),('original_three','D05_Ward')]:
            row = published[var,model]
            require(row['full']=='True' and int(row['points'])==120 and int(row['systems'])==9, (var,model))
            reference[source] = {k:float(row[k]) for k in DIRECTION}
            compare(var,source,reference[source])
        for seed in SEEDS:
            compare(var,'seed_'+str(seed),evaluate(y,tests,data_rows[seed]))
        sums = [0.]*len(y)
        for t,row in all_rows.items():
            a,b,c = (data_rows[s] for s in t)
            scores = [(u+v+w)/3. for u,v,w in zip(a,b,c)]
            for j,v in enumerate(scores):
                sums[j] += v
            result = evaluate(y,tests,scores)
            row.update({var+'_'+k:v for k,v in result.items()})
            if t in DISJOINT:
                compare(var,DISJOINT[t],result)
        max_delta = max(abs(s/len(TRIPLES)-p) for s,p in zip(sums,mean30))
        require(max_delta<=EPS, (var,'all triple mean vs direct mean',max_delta))
        for key,sign in DIRECTION.items():
            column = var+'_'+key
            vals = sorted(row[column] for row in all_rows.values())
            avg = fmean(vals)
            selected = fmean(all_rows[t][column] for t in DISJOINT)
            distribution.append(dict(variant=var,metric=key,n=len(vals),mean=avg,sd_population=pstdev(vals),
                                     minimum=vals[0],p05=quantile(vals,.05),median=quantile(vals,.5),
                                     p95=quantile(vals,.95),maximum=vals[-1],mean_disjoint_10=selected,
                                     mean_minus_disjoint=avg-selected,H=reference['H'][key],
                                     original_three=reference['original_three'][key],mean30=reference['mean30'][key]))
            for label,ref in reference.items():
                baseline = ref[key]
                better = sum((x-baseline)*sign>EPS for x in vals)
                worse = sum((x-baseline)*sign< -EPS for x in vals)
                equal = len(vals)-better-worse
                comparison.append(dict(variant=var,metric=key,reference=label,reference_value=baseline,
                                       delta_mean=avg-baseline,better=better,equal=equal,worse=worse,
                                       fraction_better=better/len(vals),fraction_equal=equal/len(vals),
                                       fraction_worse=worse/len(vals)))
        print(f'{var}: max difference between mean triplet prediction and mean30 = {max_delta:.3g} mm')
    require(len(checks)==84, '84 reference comparisons')
    for filename,records in [('all.csv',list(all_rows.values())),('distribution.csv',distribution),
                             ('comparisons.csv',comparison),('checks.csv',checks)]:
        table(HERE/filename,records,write)
    print('OK | 4060 triples x 2 variants x 4 metrics | 84 reference rows | no refitting')


if __name__=='__main__':
    args = argparse.ArgumentParser()
    args.add_argument('--base',type=Path,default=HERE.parent,help='Path to gfa_r9')
    args.add_argument('--write',action='store_true',help='Recreate four CSV files beside this script')
    opts = args.parse_args()
    run(opts.base,opts.write)
