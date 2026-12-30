"""D16. Independent historical example, never used for training or model selection.

Physical coordinates and binary states read independently twice from Liu et al.,
Scientific Reports 11, 3903, doi:10.1038/s41598-021-83384-w, Fig. 2b-c.
Four laser rates are as reported, no conversion from sputtering or ribbon data.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from .predict import tables
from .physics import predict_system,score_compositions
from .metrics import pairs,win

RATES=np.array([1e6,2.5e5,1.8e4,4.2e3])
DATA=Path('data')
RAW=Path('raw/rcoff')
DOI='10.1038/s41598-021-83384-w'

def limits(states):
    """Paper uses R<Rc for crystalline SEM and R>Rc for featureless SEM."""
    if len(states)!=4 or not set(states)<=set([0,1]) or np.any(np.diff(np.asarray(states,dtype=int))>0):
        raise ValueError('invalid_or_nonmonotone')
    amorph=RATES[np.asarray(states,dtype=bool)]
    crystal=RATES[~np.asarray(states,dtype=bool)]
    lo=crystal.max(initial=0)
    hi=amorph.min(initial=np.inf)
    assert lo<hi
    return {'Rc_low_K_s':lo,'Rc_high_K_s':hi,'low':-np.log10(hi),
            'high':(-np.log10(lo) if lo else np.inf),'open_low':1,'open_high':1}

def recover():
    cols=[(80,11,9),(74,15,11),(70,18,12),(62,24,14),(54,31,15),(45,39,16),(37,48,15),(32,52,16)]
    read1=np.array([[0,1,1,1,1,1,1,1],[0,0,1,1,1,1,1,0],[0,0,0,1,1,1,0,0],
                    [0,0,0,0,1,1,0,0],[0]*8],dtype=int)
    other=[range(2,9),range(3,8),range(4,7),range(5,7),[]]
    read2=np.array([[int(i in ones) for i in range(1,9)] for ones in other])
    assert np.array_equal(read1,read2) and all(sum(c)==100 for c in cols)
    rows=[]; states=[]; conflicts=[]
    for i,(al,ge,ni) in enumerate(cols):
        common=dict(source='D16',paper_doi=DOI,figure='2b',column=i+1,
                    formula=f'Al{al}Ge{ge}Ni{ni}',Al=al,Ge=ge,Ni=ni,system='Al-Ge-Ni',
                    status='previously_known_illustration',double_read_agrees=1)
        for j,rate in enumerate([1e8,*RATES]):
            states.append(dict(**common,process='laser' if j else 'as_sputtered',
                          figure_row=j+1,R_K_s=rate,approximate_rate=1,
                          AM_read1=read1[j,i],AM_read2=read2[j,i],state_basis='dashed_boundary'))
        try:lim=limits(read1[1:,i])
        except ValueError as ex:
            conflicts.append(dict(**common,reason=str(ex)))
            continue
        rows.append(dict(**common,**lim,target='-log10Rc',process='laser'))
    if conflicts: raise ValueError(conflicts)
    pd.DataFrame(columns=['column','reason']).to_csv(DATA/'laser_conflicts.csv',index=False)
    pd.DataFrame(states).to_csv(DATA/'laser_states.csv',index=False)
    d=pd.DataFrame(rows)
    d.to_csv(DATA/'laser_intervals.csv',index=False)
    # The last composition is inconsistent between the text and Fig. 3b.
    ribbon=[('Al51Ge35Ni14',54,'=',8888),('Al58Ge30Ni12',26,'=',8889),
            ('Al66Ge25Ni9',16.5,'=',8890),('Al69Ge22.5Ni8.5',16,'<',8891)]
    pd.DataFrame([dict(source='D16',paper_doi=DOI,figure='3b',formula=f,thickness_um=t,
                      sign=sign,process='meltspin',D13_related_id=idx,
                      D13_formula='Al69Ge24Ni7' if idx==8891 else f,
                      conflict='formula_in_text_vs_figure' if idx==8891 else '') for f,t,sign,idx in ribbon]
                ).to_csv(DATA/'laser_ribbon_check.csv',index=False)
    return d

def evaluate(d):
    r,h=tables()
    model=predict_system(['Al','Ge','Ni'],r,h,prior=True,free_energy=True)
    (DATA/'laser_model.json').write_text(json.dumps(model,indent=2,allow_nan=False))
    x=d[['Al','Ge','Ni']].to_numpy()/100
    scores=score_compositions(x,model)
    pd.DataFrame({'formula':d.formula,**scores}).to_csv(DATA/'laser_scores.csv',index=False)
    i,j=pairs(d)
    assert len(i)==23
    out=[]
    for name,z in scores.items():
        ok=np.isfinite(z).all()
        out.append(dict(method=name,system='Al-Ge-Ni',n=len(x),pairs=len(i),
                    correct=win(z,i,j) if ok else np.nan,
                    C=win(z,i,j)/len(i) if ok else np.nan,
                    status=model['status'].get(name,'ok')))
    pd.DataFrame(out).to_csv(DATA/'laser_metrics.csv',index=False)
    print(pd.DataFrame(out).to_string(index=False))

def run():
    for name in ('D16.aws.jpg','D16.fig2.jpg','D16.aws.pdf','D16.aws.xml','D16.supp.docx'):
        meta=json.loads((RAW/(name+'.meta.json')).read_text())
        assert hashlib.sha256((RAW/name).read_bytes()).hexdigest()==meta['sha256']
    try:limits([1,0,1,0])
    except ValueError:pass
    else:raise AssertionError('non-monotone sequence accepted')
    evaluate(recover())

if __name__=='__main__':run()
