"""Post-hoc partial-map check. Zhao 600 °C only. No label supplied."""
from round9.w09.section import *
S1='Al-Er-Ni';E1=S1.split('-')
def point(formula):
    d=parse(formula)
    r=np.array([d.get(k,0)for k in E1],float);return r/r.sum()
def main():
    r0,v=tables();model=predict_h_phase(S1,r0,v)
    r=np.array(model['radii']);q=r/r.mean();k=q+1/(sum(1/q)-1/q)
    assert model['heats']==[-38.,-22.,-34.]
    H=np.array(model['centres']['H'])
    X=point('Er60Ni20Al20')
    tab=pd.read_csv(D/'rare/reserve.csv')
    assert tab[tab.formula=='Er60Ni20Al20'].kind.tolist()==['sample']
    # Reference stoichiometries, no attempt to recover the limits of solid solutions.
    rows=[]
    for idx,formula in enumerate('Al19Ni5Er3 Al9Ni3Er Al14Ni7Er3 Al4NiEr Al3Ni2Er Al2NiEr AlNi8Er3 Al2Ni6Er3 AlNi2Er2 AlNiEr AlNiEr4 AlNi6Er13 AlNi2Er'.split(),1):
        rows.append(['tau'+str(idx),formula,*point(formula),'nominal'if idx!=5 else 'reference_x0'])
    for a in E1:rows.append([a,a,*point(a),'vertex'])
    frame=pd.DataFrame(rows,columns=['key','formula',*E1,'type'])
    emit('Er_points',frame)
    p0=frame[E1].values
    m=predict_h_phase(S1,r0,v,p0)
    result=[];witness=[]
    def run(p,tag):
        for j,h in enumerate(H):
            z,a,inds,w=independent(h,r,p);g=((p-z)**2@q).min()
            width=np.sqrt(g/k)
            score=-50*abs(z-X).sum()
            result.append([tag,j+1,*h,*a,*z,*list(z-width),*list(z+width),score,max(abs(h-(1-f)*z-f*a))])
            if tag=='reference':
                np.testing.assert_allclose(m['centres']['H15'][j],z,rtol=0,atol=1e-8)
                assert inds.tolist()==[[7],[10]][j]
                assert max(z-width)>0 and min(z-width)>0 and z[1]+width[1]<.67
                if j==1:
                    assert z[1]+width[1]>2/3
                    for t in [2/3,.667,.668,.669,.67]:
                        b=z.copy();b[1]=t;b[[0,2]]-=(t-z[1])*(1/q[[0,2]])/(1/q[[0,2]]).sum()
                        assert min(b)>0 and abs(sum(b)-1)<1.e-10
                        dd=(b-z)**2@q
                        assert abs(dd-k[1]*(t-z[1])**2)<1.e-12
                        zz,bb,ii,ww=independent(h,r,np.vstack([p,b]))
                        assert bool(dd<g)==bool(max(abs(z-zz))>1e-8)
                        witness.append([*b,dd-g,*zz,-50*abs(zz-X).sum()-score])
    run(p0,'reference')
    for idx in [7,10]:run(np.delete(p0,idx,axis=0),'remove_tau'+str(idx+1))
    for dx in [-.002,-.001,.001,.002]:
        p=p0.copy();p[10]+=np.array([-.5,1,-.5])*dx
        run(p,'tau11_%+.3f'%dx)
    b=pd.DataFrame(result,columns='case centre hAl hEr hNi pAl pEr pNi zAl zEr zNi Al_min Er_min Ni_min Al_max Er_max Ni_max score balance'.split())
    assert len(b)==14 and (b.balance<1.e-10).all()
    emit('Er_centres',b)
    emit('Er_perturb',pd.DataFrame(witness,columns='test_Al test_Er test_Ni excess zAl zEr zNi score_change'.split()))
    print(b[(b.centre==2)|(b.case=='reference')][['case','centre','zEr','Er_max','score']].round(7).to_string(index=False))
if __name__=='__main__':main()

