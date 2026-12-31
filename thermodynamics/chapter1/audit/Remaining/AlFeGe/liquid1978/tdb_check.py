"""Cross-check the LIQUID-only TDB using pycalphad. Run after calculate.py."""
import csv, math
from pathlib import Path
import numpy as np
import pycalphad as pc
from pycalphad import variables as v

BASE=Path(__file__).resolve().parent
DB=pc.Database((BASE/'input/Al-Fe-Ge.tdb').read_text('ascii'))
def read(p):
    with (BASE/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def main():
    if not __debug__:raise RuntimeError()
    comps=['AL','FE','GE']
    m=pc.Model(DB,comps,'LIQUID')
    assert list(DB.phases)==['LIQUID'] and [str(x.species) for x in m.site_fractions]==comps
    obs=read('../results/archive17.csv')
    pts=np.array([[float(r[k])for k in ['x_Al','x_Fe','x_Ge']]for r in obs])
    test=np.array([[0.,1-i/10,i/10] for i in range(11)])
    out=[]
    for temp,p in [(1740,pts),(1870,test)]:
        grid=np.vstack((p,np.eye(3)))
        def prop(z):return pc.calculate(DB,comps,'LIQUID',T=temp,P=101325,points=grid,output=z)[z].values.ravel()/1000
        hm,gm,hmm=map(prop,('HM','GM','HM_MIX'))
        delta_h=hm[:-3]-p@hm[-3:]
        delta_g=gm[:-3]-p@gm[-3:]
        assert np.isfinite(delta_g).all() and np.max(np.abs(delta_h-hmm[:-3]))<1.e-8
        rows=read('results/calc.csv' if temp==1740 else 'results/replay1870.csv')
        assert len(rows)==len(p)
        for c,r,h,g,hh in zip(p,rows,delta_h,delta_g,hmm):
            ge=g-8.3145e-3*temp*sum(x*math.log(x) for x in c if x>0)
            if temp==1740:
                expected=float(r['C2_exp']); expected_ge=float(r['Gex']); tag=r['id']
            else:
                expected=float(r['H_J_mol'])/1000; expected_ge=float(r['Gex_J_mol'])/1000;tag='Ge_'+r['x_Ge']
            assert abs(h-expected)<1e-8 and abs(ge-expected_ge)<1e-7,(tag,h-expected,ge-expected_ge)
            out.append(dict(id=tag,T_K=temp,P_Pa=101325,version=pc.__version__,HM_MIX=hh,
                            H_from_unary_subtraction=h,G_mix=g,Gex=ge,dH=h-expected,dGex=ge-expected_ge))
    with (BASE/'results/pycalphad.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        w.writeheader()
        for r in out:w.writerow({k:format(v,'.12g') if isinstance(v,float)else v for k,v in r.items()})
    print(pc.__version__,len(out),max(abs(r['dH'])for r in out),max(abs(r['dGex'])for r in out))
if __name__=='__main__': main()
