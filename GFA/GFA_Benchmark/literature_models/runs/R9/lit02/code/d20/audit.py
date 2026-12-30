"""Audit GFA data, Figure 5 and loss masks separately from the D20 benchmark fit."""
import argparse,io,json,sys,zipfile
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
from decimal import Decimal
import train as t
import numpy as np
import pandas as pd
from features_d20 import features,TABLE
from train import torch

HERE=Path(__file__).resolve().parent
LIT=HERE.parents[1]
sys.path.insert(0,str(LIT/'kit'))
from overlap_u00 import key

# Manual marker-centre readings from the original 2041x723 embedded Fig. 5 raster.
# Each row gives Cu at.%, y in Fig. 5a, y in Fig. 5b. Coordinates from top, in px.
MARKERS=np.array([
    [0,625,98],[28,354,519],[30,341,536],[33,322,559],[40,285,598],
    [46,256,618],[50,240,623],[56,216,620],[60,202,610],[62,194,602],
    [64,188,595],[65,185,589],[70,170,557],[75,156,514],[80,143,459],
    [95,109,216],[100,100,98]],float)


def fig5(out):
    c=MARKERS[:,0]/100
    x=np.column_stack([c,1-c])
    elements=['Cu','Zr']
    f=features(elements,x,True)
    a=100*(x@np.array([TABLE[e]['n_d'] for e in elements]))/f['valence_electrons']
    b=f['mixing_Gibbs_free_energy']
    # Axis calibration: 50 and 90% left, 0 and -35000 right.
    px_a=625-(a-50)*(625-111)/40
    px_b=98-b*(614-98)/35000
    delta_a=np.abs(px_a-MARKERS[:,1])
    delta_b=np.abs(px_b-MARKERS[:,2])
    pd.DataFrame(dict(Cu_at_pct=MARKERS[:,0],y_a_px=MARKERS[:,1],y_b_px=MARKERS[:,2],
                      d_pct=a,G_J_mol=b,delta_a_px=delta_a,delta_b_px=delta_b)).to_csv(out/'fig5.csv',index=False)
    assert delta_a.max()<4 and delta_b.max()<4,(delta_a.max(),delta_b.max())
    return dict(max_err_a_px=float(delta_a.max()),max_err_b_px=float(delta_b.max()))


def author_data(base,out):
    with zipfile.ZipFile(HERE/'GFA.zip') as archive:
        member=next(i for i in archive.namelist() if i.endswith('/data/data.csv'))
        d20=pd.read_csv(io.BytesIO(archive.read(member)))
    xls=LIT/'assets/extra/supp 1.xlsx'
    assert sha256(xls.read_bytes()).hexdigest()=='d301232c35ee309b841bd68265d68f786c1ea53a0526b3b87c52ce1eba22a2fb'
    u00=pd.read_excel(xls,engine='openpyxl')
    u00.GFA=u00.GFA.fillna('Crystal')
    sources=defaultdict(list)
    for i,text in enumerate(u00.composition):
        sources[key(text)].append(i)
    keys=d20.composition.map(key)
    d20['d20_csv_line']=np.arange(2,len(d20)+2)
    d20['SI1_excel_rows']=['|'.join(str(i+2) for i in sources.get(k,[])) for k in keys]
    d20['shared_u00']=d20.SI1_excel_rows!=''
    equal=[]
    for k,label,diam in zip(keys,d20.GFA,d20.Dmax):
        equal.append(any(u00.GFA.iat[i]==label and
                         (u00.D_max.iat[i]==diam or pd.isna(u00.D_max.iat[i]) and pd.isna(diam))
                         for i in sources.get(k,[])))
    d20['shared_class_and_D']=equal
    # Direct branch test on the original, unmerged rows, independent of the
    # exact duplicate handling in the historical version of metallurgy.
    # features.load_data fills gaps with -1 before GFA.ensure_default_values_glass.
    raw=d20.Dmax.fillna(-1)
    d20['GFA_after_simple']=np.select([raw==0,raw<=.15],['Crystal','Ribbon'],default='BMG')
    d20['D_after_simple']=np.select([raw==0,raw<=.15],[0,.15],default=raw)
    assert d20.loc[d20.GFA=='Ribbon','Dmax'].eq(.15).all()
    assert d20.loc[d20.GFA=='Crystal','Dmax'].eq(0.).all()
    assert d20.loc[d20.Dmax.isna(),'D_after_simple'].eq(.15).all()
    d20[['d20_csv_line','GFA','Dmax','GFA_after_simple','D_after_simple','SI1_excel_rows',
         'shared_u00','shared_class_and_D']].to_csv(out/'source_rows.csv',index=False)
    stats=d20.groupby('GFA').agg(n=('GFA','size'),D_obs=('Dmax','count'),
                                 composition_in_U00=('shared_u00','sum'),
                                 class_D_in_U00=('shared_class_and_D','sum'))
    stats.to_csv(out/'source_summary.csv')
    labels=pd.read_csv(base/'labels.csv')
    overlap=[]
    for system,group in labels.groupby('system'):
        targets=defaultdict(list)
        for r in group.itertuples():
            k=tuple((e,Decimal(str(v*100)).quantize(Decimal('0.0000000001')))
                    for e,v in zip(system.split('-'),[r.x1,r.x2,r.x3]))
            targets[k].append(r.obs_id)
        for i,k in enumerate(keys):
            if not set(system.split('-')).issubset(dict(k)):
                continue
            overlap.append(dict(system=system,d20_csv_line=i+2,composition=d20.composition.iat[i],
                                GFA=d20.GFA.iat[i],Dmax=d20.Dmax.iat[i],exact=k in targets,
                                obs_ids='|'.join(targets.get(k,[])),U00_rows=d20.SI1_excel_rows.iat[i]))
    pd.DataFrame(overlap,columns=['system','d20_csv_line','composition','GFA','Dmax','exact',
                                 'obs_ids','U00_rows']).to_csv(out/'overlap.csv',index=False)
    example=d20.loc[d20.composition=='Cu50Zr50'].iloc[0]
    assert (example['Tl'],example['Tg'],example['Tx'],example['Dmax'])==(1237.,686.,744.,2.)
    return dict(rows=len(d20),unique_formulas=keys.nunique(),shared_unique_formulas=keys[d20.shared_u00].nunique(),
                shared_rows=int(d20.shared_u00.sum()),shared_labels=int(sum(equal)),
                missing_D_raw=int(raw.eq(-1).sum()),changed_class_raw=int((d20.GFA_after_simple!=d20.GFA).sum()),
                supersets=len(overlap),exact=sum(v['exact'] for v in overlap),
                exact_known_D=sum(v['exact'] and bool(pd.notna(v['Dmax'])) for v in overlap))


def tests(base,out,repeat):
    pred=torch.tensor([3.,.5,.5,.5,2.],requires_grad=True)
    vals=t.masked_huber(pred,torch.tensor([float('nan'),-1.,0.,.15,2.]))
    vals.sum().backward()
    assert torch.allclose(vals,torch.tensor([0.,0.,.125,.06125,0.]))
    assert torch.allclose(pred.grad,torch.tensor([0.,0.,.5,.35,0.]))
    assert torch.allclose(torch.nn.LayerNorm(1,eps=.001)(pred[:,None]),torch.zeros_like(pred[:,None]))
    d=pd.read_csv(base/'labels.csv').set_index('obs_id')
    modified=d.copy()
    modified[['Tg','Tl','Tx','Dmm','low','high','temperature_unit','formula']]=np.nan
    source_matrix,_=t.describe(d)
    scrambled,_=t.describe(modified)
    np.testing.assert_array_equal(source_matrix.to_numpy(),scrambled.to_numpy())
    a=np.array([[.55,.36,.09],[.555,.345,.1]])
    A=features(['Mg','Cu','Yb'],a)
    np.testing.assert_allclose(A,features(['Cu','Yb','Mg'],a[:,[1,2,0]]),rtol=1e-11,atol=1e-12)
    f=features(['Mg','Cu','Yb'],a,True)
    pd.DataFrame(f).to_csv(out/'input_check.csv',index=False)
    result=dict(mask_loss=vals.detach().tolist(),mask_gradient=pred.grad.tolist(),feature_count=source_matrix.shape[1],
                test_label_scramble_equal=True,permutation_equal=True)
    if repeat:
        split=next(f for f in sorted((base/'splits').glob('*.csv')) if f.stem not in ('blocked','extended_ids'))
        s=pd.read_csv(split)
        tr=d.loc[s.loc[s.role=='train','obs_id']]
        te=d.loc[s.loc[s.role=='test','obs_id']]
        X=source_matrix.loc[tr.index].to_numpy()
        mu=X.mean(0)
        sigma=X.std(0).clip(min=1e-7)
        scale=lambda a:torch.as_tensor(np.ascontiguousarray((a-mu)/sigma))
        net,_=t.learn(scale(X),t.targets(tr),True,t.SEEDS[0])
        y=t.predict(net,scale(scrambled.loc[te.index].to_numpy()))
        seeds=pd.read_csv(out/'seeds.csv')
        ref=seeds[(seeds.fold==split.stem)&(seeds.model_id==t.IDS[0])&(seeds.seed==t.SEEDS[0])].set_index('obs_id')
        err=float(np.abs(ref.loc[te.index].pred_mm.to_numpy()-y).max())
        assert err<1e-10
        result.update(repeat_fold=split.stem,repeat_max_error_mm=err)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--repeat',action='store_true')
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    checks=dict(fig5=fig5(args.out),sources=author_data(args.base,args.out),
                controls=tests(args.base,args.out,args.repeat))
    print(checks)
    (args.out/'checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
