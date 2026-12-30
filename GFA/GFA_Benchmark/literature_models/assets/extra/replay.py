"""Audit Samavatian SI, recover elemental tables from descriptors without target data.
Run as python -B assets/extra/replay.py --out DIR. Does not modify SI files.
"""
import argparse, hashlib, itertools, json, sys
from pathlib import Path
import numpy as np
import openpyxl
import pandas as pd
import scipy.io as sio
from threadpoolctl import threadpool_limits
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parents[1]/"kit"))
from overlap_u00 import parse,key
names="AN density VEC XM Hmix AW Tm Cp XP S group Tb K I1 Gmix period LP Hf I2 viscosity Rc Rm V Eea W".split()
linear=[i for i in range(25) if i not in [4,9,14,19,22]]

def features(x,b,h,duplicate=False):
    out=np.zeros((len(x),25))
    out[:,linear]=x@b
    out[:,4]=2*np.sum(x*(x@h),axis=1)
    out[:,9]=-np.sum(x*np.log(np.where(x>0,x,1)),axis=1)
    if duplicate:
        # SI1 row 7533 has two separate Cu10 entries in its entropy.
        out[7533-2,9]+=.2*np.log(2)
    out[:,14]=out[:,4]-out[:,6]*out[:,9]
    volume=b[:,4]/b[:,1]
    etaV=1.655e-7*np.sqrt(b[:,4]*b[:,5])*volume**(1/3)
    out[:,19]=np.exp(x@np.log(etaV)+(1-x.sum(axis=1))*np.log(3.99031265e-10)-.155*out[:,4]/(8.3145*out[:,6]))/(x@volume)
    out[:,22]=4*np.pi/3*(x@(b[:,16]**3))
    return out

def flatten(d,w):
    # Data stores the 25 entries row-by-row in 5x5 matrices.
    x=d.reshape(-1,5,5)
    blocks=np.lib.stride_tricks.sliding_window_view(x,(2,2),axis=(1,2))
    assert np.array_equal(w,np.repeat(w[:,:,:1],20,axis=2))
    v=np.maximum(0,np.einsum("nijab,ab->nij",blocks,w[:,:,0]))
    pool=v.reshape(-1,2,2,2,2).mean(axis=(2,4))
    return np.column_stack([np.tile(pool.transpose(0,2,1).reshape(-1,4),(1,20)),x.transpose(0,2,1).reshape(-1,25)])

def forward(d,a):
    n=a["net_Dmax"]
    q=flatten(d,a["WC_Dmax"])
    s=n["inputs"]["processSettings"]
    v=(q-s["xoffset"])*s["gain"]+s["ymin"]
    for i,b in enumerate(n["b"]):
        w=n["IW"][0] if not i else n["LW"][i,i-1]
        v=v@np.atleast_2d(w).T+b
        if i<3:v=np.tanh(v)
    t=n["outputs"][-1].processSettings
    return ((v-t.ymin)/t.gain+t.xoffset).ravel()

def replay(rows,d,out):
    a=sio.loadmat(p/"D_max/CBNN_Dmax.mat",simplify_cells=True)
    tr=a["tr_Dmax"]
    indices={name:np.asarray(tr[name+"Ind"],int)-1 for name in ("train","test","val")}
    assert sorted(np.concatenate(list(indices.values())))==list(range(7604))
    y=np.array([float(r[2]) if isinstance(r[2],(float,int)) else np.nan for r in rows])
    sel=np.isfinite(y)
    pred=forward(d[sel],a)
    err=(pred-y[sel])**2
    summary=dict(n=int(sel.sum()),n_class=sum(r[1]!="BMG" and v for r,v in zip(rows,sel.tolist())),
                 kernel=float(a["WC_Dmax"].ravel()[0]),n_unique_kernels=1,mse_all=float(err.mean()))
    output=pd.DataFrame(dict(SI_row=np.flatnonzero(sel)+2,formula=[r[0] for r,v in zip(rows,sel) if v],D_mm=y[sel],pred_mm=pred))
    for key,ix in indices.items():
        summary[key]=dict(n=len(ix),rmse_mm=float(np.sqrt(err[ix].mean())))
        output.loc[ix,"split"]=key
    print(summary)
    output.to_csv(out/"M13_replay.csv",index=False)
    (out/"M13_replay.json").write_text(json.dumps(summary,indent=2))
    assert abs(summary['mse_all']-0.61589733)<5e-9 and abs(summary['test']['rmse_mm']-3.77397)<5e-6

def overlap(rows,out):
    target=pd.read_csv(p.parents[1]/'kit/data/r9_report.csv')
    splits={}
    for label,field in [('Tg',3),('Tl',5),('Dmax',2)]:
        sm=sio.loadmat((p/'D_max' if label=='Dmax' else p)/f'CBNN_{label}.mat',simplify_cells=True)
        ix=np.array([j for j,r in enumerate(rows,2) if isinstance(r[field],(int,float))])
        splits[label]=set(ix[np.asarray(sm['tr_'+label]['trainInd'],int)-1])
    gfa=sio.loadmat(p/'CBNN_GFA.mat',simplify_cells=True)
    assert 'tr_GFA' not in gfa
    overlaps=[]
    allkeys=[key(r[0]) for r in rows]
    for sysname,g in target.groupby('system'):
        subset=set(sysname.split('-'))
        labels={key(r.formula_at):r.dmax_mm for r in g.itertuples()}
        for j,(r,z) in enumerate(zip(rows,allkeys),2):
            if not subset<=set(dict(z)):continue
            overlaps.append(dict(system=sysname,SI1_row=j,SI1_formula=r[0],SI1_D=r[2],R9_D=labels.get(z),exact=z in labels,
                 GFA_train="unknown",**{q+"_train":j in ids for q,ids in splits.items()}))
    pd.DataFrame(overlaps).to_csv(out/'M13_overlap_detail.csv',index=False)

def test_si5(a,elements,b,h,out):
    # The 12 pair terms for these independent examples are explicitly in Table S3.
    hh=h.copy()
    for i,vals in zip(['Zr','Co','Al'],[[0,-41,-44,-9,-84,-49],[-41,0,-19,-1,-38,0],[-44,-19,0,-2,-19,-22]]):
        for j,t in zip(['Zr','Co','Al','W','Si','Ni'],vals):
            hh[elements.index(i),elements.index(j)]=hh[elements.index(j),elements.index(i)]=t
    samples={'Zr51Co39Al10':3.07,'(Zr58Co11Al31)95W5':3.02,'(Zr62Co32Al6)95Si5':3.09,'(Zr63Co24Al13)95Ni5':3.08}
    results=[];summary=[]
    for filename in sorted((p/'supp 5').glob('*.xlsx')):
        data=list(openpyxl.load_workbook(filename,data_only=True,read_only=True).worksheets[0].values)[1:]
        labels=[r[0].strip("'") for r in data]
        c=[parse(r) for r in labels]
        x=np.array([[float(q.get(e,0))/100 for e in elements] for q in c])
        y=np.array([r[8] for r in data],float)
        pred=forward(features(x,b,hh),a)
        valid=np.isfinite(y)&(y!=0)
        err=abs(pred[valid]-y[valid])
        summary.append(dict(file=filename.name,n=len(y),finite_nonzero=int(valid.sum()),mean_abs_difference=float(err.mean()),max_abs_difference=float(err.max()),within_005=int((err<.005).sum())))
        for j,label in enumerate(labels):
            if label in samples:
                results.append(dict(file=filename.name,formula=label,Table3_mm=samples[label],SI5_mm=y[j],pred_mm=pred[j],pass_005=abs(pred[j]-samples[label])<.005))
    assert len(results)==4
    pd.DataFrame(results).to_csv(out/'M13_Table3.csv',index=False)
    pd.DataFrame(summary).to_csv(out/'M13_SI5.csv',index=False)

def reconstruct(out):
    for file,expected in [(p/"supp 1.xlsx","d301232c35ee309b841bd68265d68f786c1ea53a0526b3b87c52ce1eba22a2fb"),(p/"D_max/CBNN_Dmax.mat","ac23b31120cf884fffe5c9dbeb78f6193a395d417fffd08a53f6e2d2f5960319")]:
        assert hashlib.sha256(file.read_bytes()).hexdigest()==expected
    d=sio.loadmat(p/'D_max/Data.mat')['Data'][:,:,1:].transpose(2,0,1).reshape(-1,25)
    rows=list(openpyxl.load_workbook(p/'supp 1.xlsx',data_only=True,read_only=True).worksheets[0].values)[1:]
    comp=[{e:float(c) for e,c in parse(r[0]).items()} for r in rows]
    elements=sorted(set.union(*map(set,comp)))
    x=np.array([[c.get(e,0) for e in elements] for c in comp]); 
    
    replay(rows,d,out)
    overlap(rows,out)
    # Preserve unnormalised SI1 percentages (4 records are already fractions).
    # Fit 20 linear columns on consistent rows; keep only the rank-55 solution.
    x=x/100
    x[x.sum(axis=1)<.02]*=100
    ss=-np.sum(x*np.log(np.where(x>0,x,1)),axis=1)
    keep=abs(ss-d[:,9])<1e-9
    b=np.linalg.lstsq(x[keep],d[keep][:,linear],rcond=None)[0]
    err=abs(x@b-d[:,linear]);keep &= np.max(err,axis=1)<np.percentile(np.max(err[keep],axis=1),99)
    b=np.linalg.lstsq(x[keep],d[keep][:,linear],rcond=None)[0]
    keep=np.max(abs(x@b-d[:,linear]),axis=1)<1e-8
    b=np.linalg.lstsq(x[keep],d[keep][:,linear],rcond=None)[0]
    assert np.linalg.matrix_rank(x[keep])==55 and keep.sum()==7938
    assert set(np.flatnonzero(~keep)+2)=={1107,3358,7204,7357,7358,7359,7692,7693,7694,7695,7785}
    # Forensic SI3 reconstruction only, no changes to SI1 or to the benchmark.
    orig=x.copy()
    def setat(row,**q):
        x[row-2,:]=[q.get(e,0)/100 for e in elements]
    setat(1107,Al=33,Fe=33,Gd=34)
    setat(3358,B=4.8,Fe=82.2,Nd=13)
    setat(7204,C=12.9318,Fe=75.2815,P=7.63,Si=3.5101,Tm=.64659)
    for row in (7357,7358,7359):
        x[row-2,elements.index("Y")]=x[row-2,elements.index("Er")]
        x[row-2,elements.index("Er")]=0
    for row in range(7692,7696):
        setat(row,Al=7,Cu=.5,Zr=.43,Si=.5*(row-7691))
    setat(7785,Be=24.96,Cu=4,Ni=7.68,Ti=39.36,Zr=24)
    keep=np.ones(len(x),bool)
    ii,jj=np.where(np.triu(x[keep].T@x[keep],1)>0)
    M=4*x[:,ii]*x[:,jj]
    with threadpool_limits(limits=1):
        _,sv,Vh=np.linalg.svd(M,full_matrices=False)
        rank=int((sv>1e-9).sum())
        coeff=np.linalg.lstsq(M,d[:,4],rcond=None)[0]
        null=np.linalg.norm(Vh[rank:,:],axis=0)
    assert rank==464 and len(coeff)==515
    assert np.max(abs(M@coeff-d[:,4]))<1e-8
    h=np.zeros((len(elements),len(elements)))
    h[ii,jj]=h[jj,ii]=coeff
    df=pd.DataFrame(dict(first=np.array(elements)[ii],second=np.array(elements)[jj],least_norm_value=coeff,unique=null<1e-8,null_projection=null))
    df.to_csv(out/'M13_pairs.csv',index=False)
    pd.DataFrame(b,index=elements,columns=[names[i] for i in linear]).to_csv(out/'M13_properties.csv',index_label='element')
    rec=features(x,b,h,True)
    nominal=features(orig,b,h)
    norm=features(orig/orig.sum(axis=1,keepdims=True),b,h)
    a=sio.loadmat(p/"D_max/CBNN_Dmax.mat",simplify_cells=True)
    err=abs(rec-d)
    assert np.max(err)<1e-8 and np.max(abs(forward(rec,a)-forward(d,a)))<1e-7
    pd.DataFrame(dict(name=names,n=len(d),idx_F_matlab=np.arange(1,26).reshape(5,5).T.ravel(),max_abs_SI1_normalized=abs(norm-d).max(axis=0),max_abs_SI1_nominal=abs(nominal-d).max(axis=0),max_abs_reconstructed=err.max(axis=0),n_match_normalized_1e8=(abs(norm-d)<1e-8).sum(axis=0))).to_csv(out/'M13_check.csv',index=False)
    issues=[]
    for i in np.where(np.max(abs(norm-d),axis=1)>=1e-8)[0]:
        j=int(i+2)
        reason={1107:'SI3 fractions 33/33/34',3358:'SI3 Nd13, SI1 Nd14',7204:'rounding of inner group',7533:'two Cu10 entries counted separately in entropy',7785:'inner group 96 at.% in SI3, 98 in SI1'}.get(j,'SI3 uses unnormalised percentages')
        if 7357<=j<=7359:reason='SI3 uses Y where SI1 lists Er'
        if 7692<=j<=7695:reason='SI3 uses Cu0.5 Zr0.43 Al7, ignores outer group factor'
        issues.append(dict(row=j,formula=rows[i][0],reason=reason,inferred_SI3_at_pct=' '.join(f'{e}{v*100:.7g}' for e,v in zip(elements,x[i]) if v>0),sum_SI1=orig[i].sum()*100,nominal_error=abs(nominal[i]-d[i]).max(),normalized_error=abs(norm[i]-d[i]).max(),reconstructed_error=err[i].max()))
    pd.DataFrame(issues).to_csv(out/'M13_disagreements.csv',index=False)
    test_si5(a,elements,b,h,out)
    print('SI3 reconstructed|discrepancies',len(d),len(issues),'max',err.max())
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,default=p)
    out=parser.parse_args().out
    out.mkdir(exist_ok=True,parents=True)
    reconstruct(out)
