"""Re-express the published Na-Tl QCA in a liquid RK basis. No fitting."""
import csv
import math
from pathlib import Path
from statistics import fmean

BASE=Path(__file__).resolve().parent
R=8.31446261815324
T0=673.
def read(path):
    with (BASE/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(path,rows):
    with (BASE/path).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(v,'.14g') if isinstance(v,float) else v for k,v in r.items()})
def dot(u,v):
    assert len(u)==len(v)
    return math.fsum(x*y for x,y in zip(u,v))
def phi(c):
    return (c*(1-c),c/6+c**2-5*c**3/3+c**4/2,-c/4+c**2/2-c**4/4)
def ideal(c):
    return c*math.log(c)+(1-c)*math.log1p(-c) if 0<c<1 else 0.

def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    inputs=read('input.csv')
    w,b,high=([float(r[key])for r in inputs] for key in ('w673','slope','w1000'))
    assert [r['parameter']for r in inputs]==['omega','delta_XY','delta_YY']
    # Panthi figs. 1-4: c=xTl. TDB order Na,Tl uses d=1-2c.
    matrix=((1,5/8,-1/16),(0,-1/3,-1/4),(0,-1/8,1/16))
    A=[R*T0*dot(row,[x-y for x,y in zip(w,b)])for row in matrix]
    B=[R*dot(row,b)for row in matrix]
    write('rk.csv',[dict(pair='NA,TL',order=i,A_J_mol=a,B_J_mol_K=h,L673_J_mol=a+673*h,
                         L1000_J_mol=a+1000*h) for i,(a,h)in enumerate(zip(A,B))])
    def gibbs(c,t):
        u=[T0*x+(t-T0)*y for x,y in zip(w,b)]
        return R*(dot(phi(c),u)+t*ideal(c))
    tdb="""$ Na-Tl mixing only. Assessed unary reference energies are not included.
$ QCA recast from Panthi et al. DOI 10.3126/jist.v29i1.53511 (Tables 1-2).
$ Orientation per Figs. 1-4. Not Novakovic 1989. Do not use for equilibria.
ELEMENT NA BCC_A2 22.98977 0 0 !
ELEMENT TL HCP_A3 204.3833 0 0 !
TYPE_DEFINITION % SEQ * !
PHASE LIQUID % 1 1 !
CONSTITUENT LIQUID :NA,TL: !
PARAMETER G(LIQUID,NA;0) 673 +0; 1000 N !
PARAMETER G(LIQUID,TL;0) 673 +0; 1000 N !
"""
    for i,(a,h) in enumerate(zip(A,B)):
        tdb+=f'PARAMETER L(LIQUID,NA,TL;{i}) 673 {a:+.12f}{h:+.12f}*T; 1000 N !\n'
    (BASE/'Na-Tl_QCA.tdb').write_bytes(tdb.encode('ascii'))
    wt=[(T0*x+(1000-T0)*y)/1000 for x,y in zip(w,b)]
    assert max(abs(x-y) for x,y in zip(wt,high))<0.00055
    check=[]
    for r in read('markers.csv'):
        if not r['y_px']:continue
        c=float(r['x_Tl'])
        is_G=r['figure']=='2'
        # Figure 2 compares the printed row at 1000 K. Figure 4 checks dG/dT.
        def ordinate(z):
            if is_G:return ideal(z)+dot(phi(z),high)
            return T0*dot(phi(z),[x-y for x,y in zip(w,b)])/1000
        y=(51-float(r['y_px']))*(2 if is_G else 1.5)/429
        check.append(dict(**r,graph=y,reconstructed=ordinate(c),mirrored=ordinate(1-c),
                          error=ordinate(c)-y,error_mirrored=ordinate(1-c)-y))
    write('graph_check.csv',check)
    for fig in ['2','4']:
        sub=[r for r in check if r['figure']==fig]
        err=fmean(abs(r['error'])for r in sub)
        alt=fmean(abs(r['error_mirrored'])for r in sub)
        print('Fig.',fig,'MAE vs mirrored',err,alt)
        assert err<0.005 and err<alt
    obs=read('../followup/Iwase1984_table4.csv')
    assert [float(r['x_Na']) for r in obs]==[i/10 for i in range(1,10)]
    result=[]
    for k in range(101):
        u=k/100
        c=1-u
        basis=[u*c*(u-c)**i for i in range(3)]
        H=dot(A,basis)
        S=-dot(B,basis)-R*ideal(c)
        for t in (673,800,1000):
            g=gibbs(c,t)
            assert abs(g-(H-t*S))<1e-8
            dg=(gibbs(c,t+0.1)-gibbs(c,t-0.1))/0.2
            assert abs(H-(g-t*dg))<1e-6
            if k%10 or k in (0,100) or t==800:continue
            entry=dict(x_Na=u,x_Tl=c,T_K=t,G_mix_kJ_mol=g/1000,H_mix_kJ_mol=H/1000,S_mix_J_mol_K=S,
                       G_over_RT=g/(R*t),H_over_RT=H/(R*t),Iwase_G='',Iwase_H='',Iwase_S='',
                       err_G='',err_H='',err_S='',id='',err_archive_H='')
            if t==673:
                r=obs[k//10-1]
                assert float(r['T_K'])==673
                for label,val,field in [('G',g/1000,'G_kJ_mol'),('H',H/1000,'H_kJ_mol'),('S',S,'S_J_mol_K')]:
                    entry['Iwase_'+label]=float(r[field])
                    entry['err_'+label]=val-float(r[field])
                if k==50:entry.update(id=419,err_archive_H=H/1000+12.04)
            result.append(entry)
    write('comparison.csv',result)
    obs=[r for r in result if r['T_K']==673]
    print('equiatomic',obs[4])
    for label in 'GHS':
        print('MAE',label,fmean(abs(r['err_'+label])for r in obs))
if __name__=='__main__':main()
