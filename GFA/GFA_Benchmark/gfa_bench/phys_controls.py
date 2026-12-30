"""Reproducible, paired label-permutation controls for physical parameters (§6.1).

The label being reassigned is an element's identity in a physical lookup table.
Neither the experimental outcome nor its membership in a series is resampled.
Usage: python -m gfa_bench.phys_controls freeze|permute|sensitivity|summarize
"""
import argparse
import csv
import hashlib
import io
import json
from itertools import combinations, permutations
from pathlib import Path
from time import perf_counter
import numpy as np
import pandas as pd
from .physics import predict_system, score_compositions


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parameters():
    pilot = json.loads(Path('inputs/pilot_properties.json').read_text(encoding='utf8'))
    R = pilot['r_pm']
    H = {}
    for a,b,v in pd.read_csv('raw/tak.tsv',sep=r'\s+').itertuples(index=False,name=None):
        key = tuple(sorted([a,b]))
        if key in H and H[key] != v:
            raise ValueError(f'Heat conflict: {a}-{b}')
        H[key] = float(v)
    for ab,v in pilot['h_kJ_mol'].items():
        assert H[tuple(sorted(ab.split('-')))]==v
    panel = pilot['panel']
    assert all(tuple(sorted(p)) in H for p in combinations(panel,2))
    return R,H,panel


def freeze():
    """Generate the mapping and scenario specification without observations."""
    _,_,panel = parameters()
    seed = 20261228
    rng = np.random.default_rng(seed)
    permutations_seen = {tuple(panel)}
    buf = io.StringIO()
    csvout = csv.writer(buf, lineterminator='\n')
    csvout.writerow(['draw', *panel])
    for i in range(1,201):
        while True:
            mapped = tuple(rng.permutation(panel))
            if mapped not in permutations_seen:
                permutations_seen.add(mapped)
                break
        csvout.writerow([i, *mapped])
    body = buf.getvalue().encode('utf-8')
    spec = dict(seed=seed, replicates=200, permutation_panel=panel,
                permutation_types=['r','h','rh'], observed='identity', methods=['W','H','negP'],
                tracks=['meltspin','sputter'], sources=['D01','D03'], preserve_seen=True,
                sensitivity_scope='all strict D01 meltspin and D03 sputter, including prior cases',
                scenarios=['r_rounded_pm','h_all_plus1','h_all_minus1',
                           'each_h_pair_plus_or_minus1','Nd_plus_or_minus_10_percent',
                           'each_ordered_transfer_min_0.1_atpct_or_half_donor'],
                stats='C, macro within system. Pair a randomized or perturbed model only with its original on common IDs.',
                cutoffs=[0.,1.e-9], grid_n=400, registration=digest('registration.json'),
                mapping_sha256=hashlib.sha256(body).hexdigest(),
                inputs={p:digest(p) for p in ['inputs/pilot_properties.json','raw/tak.tsv']})
    for path,content in [(Path('splits/phys_permutations.csv'),body),
                         (Path('splits/phys_controls.json'),(json.dumps(spec,indent=2)+'\n').encode())]:
        if path.exists():
            if path.read_bytes()!=content:
                raise ValueError(f'Existing specification differs: {path}')
        else:
            path.write_bytes(content)
    print('SHA-256',digest('splits/phys_controls.json'))


def _series(panel_only):
    freeze()
    _,_,panel = parameters()
    data = pd.read_parquet('data/analysis.parquet')
    strict = ((data.source=='D01')&(data.track=='meltspin')) | ((data.source=='D03')&(data.track=='sputter'))
    data = data[strict]
    for (track, system, sid), g in data.groupby(['track','system','series_id']):
        elements = system.split('-')
        if panel_only and not set(elements).issubset(panel):
            continue
        assert len(elements)==3 and g.obs_id.is_unique and g.low.isin([0.,1.]).all() and (g.high==g.low).all()
        meta = dict(track=track,system=system,series_id=sid,seen=bool(g.seen.any()),
                    screened=bool(g.screened.any()),n=len(g),n_pos=int(g.low.sum()))
        yield meta, g[['x1','x2','x3']].to_numpy(), g.low.to_numpy()


def _branch(m, key):
    if key=='W':
        q = sorted([r for r in m['details'].get('W',[]) if r.get('rank',7)<=2],key=lambda r:r['rank'])
        return '|'.join(a['ref']+'_'+a['side'] for a in q)
    if key=='H':
        return '|'.join(q['host'] for q in m['details'].get('H',[]) if q['status']=='ok')
    return ''


def _records(meta,x,y,m,scenario,draw=0):
    scores = score_compositions(x,m)
    for key in ('W','H','negP'):
        s = scores[key]
        ok = np.isfinite(s).all()
        C = None
        if ok and 0<meta['n_pos']<meta['n']:
            delta = s[y==1,None]-s[y==0]
            C = float(((delta>1.e-9).sum()+.5*(abs(delta)<=1.e-9).sum())/delta.size)
        status = m['status'].get(key,'ok' if ok else 'missing_input')
        centres = m['centres'].get(key,[])
        yield dict(**meta,scenario=scenario,draw=draw,method=key,available=bool(ok),
                   status=status,n_centres=len(centres),branches=_branch(m,key),
                   centres=json.dumps(centres,separators=(',',':')),C=C)


def _permute_job(args):
    meta,x,y = args
    e = meta['system'].split('-')
    R,H,_ = parameters()
    rows = []
    m = predict_system(e,R,H)
    rows.extend(_records(meta,x,y,m,'identity'))
    cache = {}
    maps = pd.read_csv('splits/phys_permutations.csv')
    r0 = {s:R[s] for s in e}
    h0 = {tuple(sorted(pair)):H[tuple(sorted(pair))] for pair in combinations(e,2)}
    for draw,mapping in maps.set_index('draw').iterrows():
        r = {s:R[mapping[s]] for s in e}
        h = {pair:H[tuple(sorted(mapping[k] for k in pair))] for pair in h0}
        for scenario,rr,hh in [('r',r,h0),('h',r0,h),('rh',r,h)]:
            signature = (*rr.values(),*hh.values())
            if signature not in cache:
                cache[signature] = predict_system(e,rr,hh)
            rows.extend(_records(meta,x,y,cache[signature],scenario,draw))
    return rows


def _sensitivity_job(args):
    meta,x,y = args
    e = meta['system'].split('-')
    R,H,_ = parameters()
    r0 = {s:R[s] for s in e if s in R}
    h0 = {tuple(sorted(pair)):H[tuple(sorted(pair))] for pair in combinations(e,2)
          if tuple(sorted(pair)) in H}
    base = predict_system(e,r0,h0)
    rows = list(_records(meta,x,y,base,'identity'))

    def add(scenario,r,h):
        q = predict_system(e,r,h) if r!=r0 or h!=h0 else base
        rows.extend(_records(meta,x,y,q,scenario))

    add('r_rounded_pm',{s:float(round(r)) for s,r in r0.items()},h0)
    for v,direction in [(-1,'minus'),(1,'plus')]:
        add(f'h_all_{direction}1',r0,{k:a+v for k,a in h0.items()})
        for i,j in combinations(range(3),2):
            h = h0.copy()
            key = tuple(sorted([e[i],e[j]]))
            if key in h:
                h[key] += v
            add(f'h_{i+1}{j+1}_{direction}1',r0,h)
        if 'Nd' in r0:
            add(f'Nd_{direction}10pct',{**r0,'Nd':r0['Nd']*(1+v*.10)},h0)
    for i,j in permutations(range(3),2):
        perturbed = x.copy()
        shift = np.minimum(.001,x[:,i]*.5)
        perturbed[:,i] -= shift
        perturbed[:,j] += shift
        rows.extend(_records(meta,perturbed,y,base,f'x_{i+1}to{j+1}'))
    return rows


def calculate(mode,workers):
    from concurrent.futures import ProcessPoolExecutor
    jobs = list(_series(mode=='permute'))
    work = _permute_job if mode=='permute' else _sensitivity_job
    rows = []
    start = perf_counter()
    # Interleave smaller and larger systems if multiprocessing is enabled.
    jobs.sort(key=lambda job:-job[0]['n'])
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,block in enumerate(pool.map(work,jobs),1):
            rows.extend(block)
            if i%10==0 or i==len(jobs):
                print(mode,i,'/',len(jobs),round(perf_counter()-start,1),'s',flush=True)
    out = pd.DataFrame(rows).sort_values(['scenario','draw','track','system','series_id','method'])
    out.to_csv(f'outputs/phys_{mode}.csv', index=False,encoding='utf-8-sig',lineterminator='\n')
    Path(f'logs/phys_{mode}.json').write_text(json.dumps(dict(
        seconds=perf_counter()-start,workers=workers,series=len(jobs),rows=len(out),
        spec_sha256=digest('splits/phys_controls.json'),result_sha256=digest(f'outputs/phys_{mode}.csv')
    ),indent=2),encoding='utf8')


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('command',choices=['freeze','permute','sensitivity','summarize'])
    p.add_argument('--workers',type=int,default=4)
    args = p.parse_args()
    if args.command=='freeze':
        freeze()
    elif args.command=='summarize':
        from .phys_summary import summarize
        summarize()
    else:
        calculate(args.command,args.workers)
