"""Validate Hmix, Gex in the standalone QCA TDB at the tabulated temperatures."""
import numpy as np
import pycalphad as pc
from calculate import BASE,read,write,R,ideal

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    db=pc.Database((BASE/'Na-Tl_QCA.tdb').read_text('ascii'))
    comps=['NA','TL']
    m=pc.Model(db,comps,'LIQUID')
    assert list(db.phases)==['LIQUID'] and [str(x.species) for x in m.site_fractions]==comps
    out=[]
    for t in (673,1000):
        rows=[r for r in read('comparison.csv')if int(r['T_K'])==t]
        assert len(rows)==9
        pts=np.array([[float(r[k])for k in ('x_Na','x_Tl')]for r in rows])
        def calc(k):
            return pc.calculate(db,comps,'LIQUID',T=t,P=101325,points=pts,output=k)[k].values.ravel()/1000
        hm,gm=calc('HM_MIX'),calc('GM_MIX')
        assert len(hm)==len(gm)==len(rows)
        for r,h,g in zip(rows,hm,gm):
            u=float(r['x_Na'])
            dh=h-float(r['H_mix_kJ_mol'])
            # Subtract each implementation's ideal term before comparing excess Gibbs energies.
            dge=g-float(r['G_mix_kJ_mol'])-(8.3145-R)*t*ideal(u)/1000
            assert abs(dh)<1e-8 and abs(dge)<1e-8,(t,u,dh,dge)
            out.append(dict(x_Na=u,T_K=t,P_Pa=101325,version=pc.__version__,HM_MIX=float(h),GM_MIX=float(g),
                            dH=float(dh),dGex=float(dge)))
    write('pycalphad.csv',out)
    print(pc.__version__,len(out),max(abs(r['dH'])for r in out),max(abs(r['dGex'])for r in out))
if __name__=='__main__':main()
