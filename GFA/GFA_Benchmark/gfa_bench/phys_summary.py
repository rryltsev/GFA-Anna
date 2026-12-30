"""Paired C analyses and coverage diagnostics for phys_controls outputs."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from .phys_controls import digest


def _paired(path):
    verify = json.loads(Path(f'logs/phys_{path}.json').read_text(encoding='utf8'))
    fn = f'outputs/phys_{path}.csv'
    assert verify['spec_sha256']==digest('splits/phys_controls.json')
    assert verify['result_sha256']==digest(fn)
    d = pd.read_csv(fn,keep_default_na=False,na_values={'C':['']})
    keys = ['track','system','series_id','method']
    cols = ['C','available','n_centres','branches','centres']
    base = d.loc[d.scenario=='identity',keys+cols].rename(columns={k:'orig_'+k for k in cols})
    q = d.merge(base,on=keys,how='left',validate='many_to_one')
    assert q.orig_available.notna().all() and not q.duplicated(keys+['draw','scenario']).any()
    # In the strict D01 and D03 analysis there is a single series per system and process.
    assert not q.duplicated(['track','system','method','draw','scenario']).any()
    q['comparable'] = (q.n_pos>0)&(q.n_pos<q.n)
    assert ((q.available&q.comparable)==q.C.notna()).all()
    q['paired'] = q.C.notna()&q.orig_C.notna()
    q['base_pair'] = q.orig_C.where(q.paired)
    q['alt_pair'] = q.C.where(q.paired)
    q['diff'] = q.alt_pair-q.base_pair
    q['absolute_diff'] = abs(q['diff'])
    q['lost'] = q.orig_available&~q.available
    q['gained'] = ~q.orig_available&q.available
    q['two'] = q.n_centres==2
    q['common_two'] = q.two&(q.orig_n_centres==2)
    q['swap'] = q.common_two&(q.branches==q.orig_branches.str.split('|',regex=False).str[::-1].str.join('|'))
    q['changed_set'] = q.common_two&(q.branches!=q.orig_branches)&~q.swap
    q['changed_first'] = q.common_two&(q.branches.str.split('|',regex=False).str[0]!=q.orig_branches.str.split('|',regex=False).str[0])
    return q


def _aggregate(q):
    out = []
    for name,mask in [('all',np.ones(len(q),bool)), ('unseen',~q.seen),
                      ('unseen_unscreened',(~q.seen)&(~q.screened))]:
        selected = q[mask]
        groups = selected.groupby(['track','method','scenario','draw'])
        a = groups.agg(systems=('system','size'),points=('n','sum'),comparable=('comparable','sum'),
                       original_available=('orig_available','sum'),available=('available','sum'),two=('two','sum'),
                       lost=('lost','sum'),gained=('gained','sum'),common_two=('common_two','sum'),
                       swapped=('swap','sum'),changed_set=('changed_set','sum'),changed_first=('changed_first','sum'),
                       n_C=('C','count'),macro_C=('C','mean'),n_pair=('paired','sum'),
                       paired_original_C=('base_pair','mean'),paired_scenario_C=('alt_pair','mean'),
                       delta_C=('diff','mean'),mean_abs_delta_C=('absolute_diff','mean')).reset_index()
        a.insert(0,'mask',name)
        out.append(a)
    both = pd.concat(out,ignore_index=True)
    both['refusals'] = both.systems-both.available
    return both


def summarize():
    p = _paired('permute')
    s = _paired('sensitivity')
    keys = ['track','system','series_id','method']
    check = p[p.scenario=='identity'].merge(s[s.scenario=='identity'],on=keys,suffixes=('_p','_s'))
    assert len(check)==(p.scenario=='identity').sum()
    assert np.allclose(check.C_p,check.C_s,equal_nan=True,atol=1.e-12)
    pa = _aggregate(p)
    sa = _aggregate(s)
    pa.to_csv('outputs/phys_permutation_draws.csv',index=False,lineterminator='\n')
    sa.to_csv('outputs/phys_scenarios.csv',index=False,lineterminator='\n')
    groups = pa[pa.scenario!='identity'].groupby(['mask','track','method','scenario'])
    summary = groups.agg(repeats=('draw','size'),valid_draws=('delta_C','count'),
        systems=('systems','first'),comparable=('comparable','first'),
        base_available=('original_available','first'),mean_available=('available','mean'),
        mean_refusals=('refusals','mean'),mean_n_pair=('n_pair','mean'),
        min_n_pair=('n_pair','min'),max_n_pair=('n_pair','max'),
        mean_pair_C_original=('paired_original_C','mean'),mean_pair_C_random=('paired_scenario_C','mean'),
        mean_delta=('delta_C','mean'),median_delta=('delta_C','median'),
        q025_delta=('delta_C',lambda a:a.quantile(.025)),q975_delta=('delta_C',lambda a:a.quantile(.975)),
        prop_as_good=('delta_C',lambda d:np.mean(d.dropna()>=-1.e-12))).reset_index()
    assert (summary.repeats==200).all()
    summary.to_csv('outputs/phys_permutation_summary.csv',index=False,lineterminator='\n')
    print(summary[summary['mask']=='all'].round(4).to_string(index=False))
    print(sa[(sa['mask']=='all')&(sa.track=='meltspin')&(sa.method=='W')].round(4).to_string(index=False))


if __name__=='__main__':
    summarize()
