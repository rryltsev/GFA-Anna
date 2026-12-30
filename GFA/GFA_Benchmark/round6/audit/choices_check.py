"""Rebuild the top-two pools and interval-based best candidates. No model or metrics imports."""
from round6.audit.recheck import ROOT,HERE,TOL,variants,interval,ordered,hit,ML
import pandas as pd
import numpy as np
import json,hashlib

def run():
    db=ROOT/'round6';dest=HERE/'current';dest.mkdir(exist_ok=True)
    pred=pd.read_csv(db/'predictions.csv',float_precision='round_trip',dtype={'Dmm':str})
    obs=pd.read_csv(db/'observations.csv',float_precision='round_trip',dtype={'Dmm':str})
    data=obs.merge(pred,on=['obs_id','Dmm','formula','system','tier'],validate='1:1')
    facts=[]
    methods=[k for k in pred if k not in ['obs_id','formula','Dmm','tier','system']]
    for label,d in variants(data).items():
        for sys,g in d.groupby('system'):
            z=[interval(v) for v in g.Dmm]
            best=[i for i,x in enumerate(z) if not any(ordered(x,y) for y in z)]
            known=len(best)==1 or all(z[i][0]==z[i][1] for i in best)
            def names(ix):return ' | '.join(sorted(g.formula.iloc[i] for i in ix))
            for m in methods:
                if label!='target' and m in ML:continue
                values=g[m].to_numpy()
                if not np.isfinite(values).all():continue
                threshold=sorted(values,reverse=True)[1]
                fixed=np.where(values>threshold+TOL)[0]
                pool=np.where(abs(values-threshold)<=TOL)[0]
                upper,lower=hit(values,best,2)
                facts.append(dict(subset=label,system=sys,method=m,known=known,leaders_or_candidates=names(best),
                                  fixed=names(fixed),choose=2-len(fixed),tied_pool=names(pool),
                                  hit2=upper if known else np.nan,lower=upper if known else lower,upper=upper))
    keys=['subset','system','method']
    new=pd.DataFrame(facts).set_index(keys)
    assert new.index.is_unique
    new.to_csv(dest/'choices_recomputed.csv',encoding='utf-8-sig')
    info=dict(available=len(new),files={})
    for n in ['choices.csv','choices_all.csv']:
        if not (db/n).is_file():continue
        old=pd.read_csv(db/n,float_precision='round_trip').fillna({'fixed':'','tied_pool':''}).set_index(keys)
        old=old.rename(columns={'hit2_lower':'lower','hit2_upper':'upper'})
        assert old.index.is_unique and set(old.index)<=set(new.index)
        if n=='choices_all.csv':assert set(old.index)==set(new.index)
        assert set(old.columns)==set(new.columns)
        cols=[k for k in new.columns if k in old]
        pd.testing.assert_frame_equal(new.loc[old.index,cols],old[cols],rtol=0.,atol=1.e-11,check_dtype=False)
        info['files'][n]=dict(rows=len(old),fields=cols,excluded_rows=len(new)-len(old),sha256=hashlib.sha256((db/n).read_bytes()).hexdigest())
    print(info)
    (dest/'choices_checked.json').write_text(json.dumps(info,indent=2),encoding='utf8')

if __name__=='__main__':
    run()
