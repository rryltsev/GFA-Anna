"""A schema and size test only. Borrow one measured R7 series, removing it from its old role."""
from fit import *
from metrics import by_series,summary
from datetime import datetime
def test():
    parent=L/'runs/R9/lit01'
    scratch=Q/'cache'/('extension_'+datetime.now().strftime('%Y%m%d_%H%M%S'))
    base=scratch/'base';out=scratch/'out'
    (base/'splits').mkdir(exist_ok=False,parents=True)
    d=read(parent/'labels.csv');b=read(parent/'training_blocked.csv')
    x=b[b.system=='B-Co-Mo'].copy();b=b[b.system!='B-Co-Mo'].copy()
    assert len(x)==15 and len(b)==26 and x.low.nunique()==3
    x['panel']='simulation';d=pd.concat([d,x],ignore_index=True)
    c=js(parent/'config.json');c['snapshot']='size_test_only'
    dump(base/'config.json',c);write(base/'labels.csv',d);write(base/'training_blocked.csv',b)
    assert len(list(folds(d,b,c,base)))==11
    subprocess.run([sys.executable,'-B',Q/'pool/prepare.py','--base',base,'--out',out/'pool'],check=True)
    run(base,out,scratch/'work')
    z=read(out/'ward_seeds.csv')
    assert len(z)==2700
    p=z.groupby(['obs_id','series','system','source_group','panel','model_id','variant'],as_index=False).score.mean()
    p['pred_mm']=p.score.where(p.model_id!=GFA)
    ss=summary(by_series(p,d.set_index('obs_id'),c))
    assert len(ss)==8 and ss.full.all() and ss.points.eq(135).all() and ss.systems.eq(10).all()
    assert read(out/'training.csv').query("variant=='blocked' and model_id=='D05_Ward'").n_train.item()==26
    audit=dict(test='additional series from existing blocked set, not fresh evidence',system='B-Co-Mo',n_test=len(d),n_blocked=len(b),
               models=4,variants=2,folds=11,systems=int(ss.systems.min()),complete_rows=len(p),seed_rows=len(z),passed=True)
    dump(Q/'cache/extension_test.json',audit)
    print(audit)
if __name__=='__main__':test()
