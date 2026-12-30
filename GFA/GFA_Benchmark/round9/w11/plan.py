"""Freeze inputs and the scope of retrospective tests before geometry calculations."""
from round8.strict import P,js,sha,write,lock,save,parse,normalize,key
from gfa_bench.predict import tables
from branch_H.method.hphase import predict_h_phase,score_compositions
from round9.w10.ir import proj,solve
from round9.w10.rank import distance
from datetime import datetime,timezone
import numpy as np,pandas as pd,sys
D=P('round9/w11');w=D.parent;A=D/'phase';d=D/'supp';U=w/'w10';R=P('round8')
s1='Ir-Ni-Ta';s2='Mg-Sr-Zn';s3='Ca-Mg-Ni';f=.15
def prereg():
    lock()
    p=D/'plan.json';h=D/'plan.sha256'
    if '--register'in sys.argv:
        assert not p.exists()and not h.exists()
        external=list(map(P,js(U/'plan.json')['sha256']))
        paths=external+[U/p for p in ['inputs.csv','plan.py','rank.py','ir.py','additional.py','supp/Ir1b.png','ir_scores.csv','ir_regions.csv','ir_pairs.csv','ir_support.csv','maps/crossref.csv','maps/markers.csv','manifest.json']]
        paths += [D/'plan.py',R/'Резерв.csv',d/'Sr15.pdf',A/'TaChapter.pdf',A/'Ir_ranges.csv',A/'Ir_points.csv',A/'Ir_sensitivity.csv',w/'review10/sha256.json',w/'w07/light/MgSrCalc.pdf',w/'w03/Резерв_03.csv']
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),status='Retrospective. Prior labels and w10 results known. All systems outside the strict nine, no C or Hit, no use of experimental response to tune the model or select a preferred phase representation.',fixed='H and f=0.15 as in w10. Inspect duplicate entries, verify conservation of atoms and active products. Uncertainties in measurement, composition, temperature and reported identity are distinct.',tasks=[
            'Ir-Ni-Ta: compare Shabalin 900 C intervals with 14 areas in Li Fig.1b. Evaluate marginal envelopes for 4 and 10 separately, including removal versus nominal supplementation, check phase 0 not pictured. Quantify local sensitivity to reading and to individual fields. Re-evaluate the unresolved pair from w10 without moving fields to favor outcomes. Record which changes can affect the first or second centre. No inferred diameter from drawings.',
            'Mg-Sr-Zn: at 300 C distinguish studied 0-35at% Sr from inferred regions, liquid from solid. Compare equilibrium compositions of Table 3 with ranges, structural formulae, and stated measurement errors. Check binary and ternary conflicts, compositional closure and inferred additional phases. Compare fixed one-point predictions for the historical Sr60Mg18Zn22 with no statistics. No transport from other temperatures.',
            'Ca-Mg-Ni: if inputs obtained, compare equilibrium and calculated studies. Keep rod and suspect wedge measurements separate. For any other supplied map report state and limits without claiming independent Dmax.'],
            sha256={p.as_posix():sha(p)for p in sorted(set(paths))}))
        h.write_text(sha(p),encoding='ascii')
    assert h.read_text()==sha(p)
    for p,h in js(p)['sha256'].items():assert sha(p)==h,p
def tab(name,cols,rows):
    df=pd.DataFrame(rows,columns=cols.split())
    p=D/(name+'.csv')
    if '--record'in sys.argv and not p.exists():save(df,p)
    b=pd.read_csv(p,keep_default_na=False,dtype=str).astype({c:float for c in df if df[c].dtype.kind in 'iuf'})
    pd.testing.assert_frame_equal(df,b,rtol=0,atol=1e-9,check_dtype=False)
    return df
def model(s):
    m=predict_h_phase(s,*tables());a=np.array(m['radii'])
    return np.array(m['centres']['H']),a/a.mean()
def test(H,q,pts):
    assert np.all(np.isfinite(pts))and pts.min()>=-1e-11 and max(abs(pts.sum(1)-1))<1e-8
    assert len(np.unique(pts.round(10),axis=0))==len(pts)
    out=[]
    for h in H:
        z,p,n,wgt,it,v=solve(h,pts,q)
        assert min(z)>1e-7 and min(wgt)>-1e-8
        assert max(abs(h-(1-f)*z-f*p))<1e-10 and abs(sum(wgt)-1)<1e-10
        assert max(abs(wgt@pts[n]-p))<1e-10
        assert max(abs((pts[n]-z)**2@q-v))<1e-9
        out.append((z,p,n,wgt,it,v))
    return out
if __name__=='__main__':prereg()
