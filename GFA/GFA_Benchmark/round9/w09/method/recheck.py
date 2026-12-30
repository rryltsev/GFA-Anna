"""Independent comparison of publisher images, patent tables and masks. No change to strict data."""
from round9.w09.plan import D,P,pd,np,emit,sha,js,parse,R
from round8.strict import data
from PIL import Image
A=D/'method'
def ce():
    z=pd.read_csv(A/'zhou.csv')
    a=pd.read_csv(A/'ce.csv')
    assert a.batch.tolist()==list(range(1,13))and z.x.tolist()==list(range(1,12))
    e=a.iloc[1:].reset_index(drop=True)
    assert np.all(e.batch==z.x+1)
    assert (e.D_mm==z.D_DSC).all()and(e.D_mm==z.D_XRD).all()
    assert (e.D_flag.eq('>=')==e.cryst_mm.isna()).all()
    np.testing.assert_allclose(e.cryst_mm,z.larger_crystalline)
    assert (e.D_mm.drop([0,1])<e.cryst_mm.drop([0,1])).all()
    assert np.where(a.Tx_C-a.Tg_C!=a.dTx_K)[0].tolist()==[11]
    q=a.loc[:,'Al':].astype(str)
    f=q.apply(lambda x:x.str.startswith('<'))
    q=q.apply(lambda x:x.str.lstrip('<').astype(float))
    s0=a.purity+q.where(~f,0).sum(axis=1)
    s1=a.purity+q.sum(axis=1)
    out=a[['batch','purity','D_flag','D_mm','dTx_K']].copy()
    out['Tx_minus_Tg']=a.Tx_C-a.Tg_C
    out['mass_sum_lower_wt']=s0;out['mass_sum_upper_wt']=s1;out['censored_elements']=f.sum(axis=1)
    emit('ce_check',out)
    print('Ce wt%, theoretical sum bounds',s0.min(),s1.max(),'; Ce #12',s0.iloc[-1],s1.iloc[-1])
    assert int(f.sum().sum())==5
    # Manual axes of Fig. 3a (publisher file). Index x is an ordinal.
    # Verify a marker of the respective colour within 2 px of each reading.
    img=np.asarray(Image.open(A/'r0_g3.jpg').convert('RGB')).astype(float)
    print('shape',img.shape)
    result=z[['x','x_px']].copy()
    result['batch']=e.batch;result['purity_XRF']=e.purity
    rules=[('purity','x_px',96,57.55,100,176.4,None),
        ('D_mm','y_D',0,47.45,20,10.0,[]),('Tg_C','y_Tg',340,99,380,61.1,[0]),
        ('Tx_C','y_Tx',400,158,450,120.8,[1]),('Tm_C','y_Tm',645,201.1,660,177.2,[2]),
        ('Tl_C','y_Tl',680,280.75,695,224.7,[1,2]),('dTx_K','y_dTx',45,329.6,75,296.1,[0,2])]
    for key,col,v0,c0,v1,c1,ch in rules:
        if ch is not None:
            for x,y in zip(z.x_px,z[col]):
                px=img[round(y)-2:round(y)+3,round(x)-2:round(x)+3]
                ok=(px.max(axis=2)<80)if not ch else (px[:,:,ch].min(axis=2)-px.min(axis=2)>43)
                assert ok.sum()>=3,(key,x,y)
        val=v0+(v1-v0)*(z[col]-c0)/(c1-c0)
        val=val-(273.15 if key.endswith('_C')else 0)
        result['approx_'+key]=val
        result['delta_'+key]=val-e[key]
        print(key,'max error',max(abs(val-e[key])))
        assert max(abs(val-e[key]))<({'purity':.03,'D_mm':.35}.get(key,2.1))
    values=e.purity.values[:,None];inferred=np.abs(values-result.approx_purity.values)
    assert np.all(inferred.argmin(axis=0)==np.arange(11))
    emit('ce_graph',result)
    base=data()[0];base=base[base.source=='Xu13'].copy()
    assert base.formula.tolist()==['Ce70Ga%dCu%d'%(x,30-x)for x in [4,6,8,10,11,12,13,15]]
    a0=base.Dmm.astype(float).values;assert a0.tolist()==[3,10,10,10,8,8,3,2]
    # Counterfactual only, without pooling any series.
    comp=np.delete(a0,2);ref=np.sign(10-comp);test=[]
    for k in sorted(a.D_mm.unique()):
        code=np.sign(k-comp)
        test.append(['>='if k==20 else '=',k,sum(code>0),sum(code==0),sum(code<0),sum(code*ref<0),sum((ref==0)&(code!=0)),sum((ref!=0)&(code==0))])
    emit('ce_contrast',pd.DataFrame(test,columns='flag D_mm higher same lower reversed split_ties new_ties'.split()))
def sm():
    z=pd.read_csv(A/'sm.csv')
    assert (z.D_rod_mm==2).all() and (z.Tx-z.Tg==z.dTx).all()
    for key in ['Tg','Tx','Tm','Tl']:
        assert z[key].eq(z[key+'_article']).all()
    y=z[['RE','cast']].copy()
    for k,v in [('Trg',z.Tg/z.Tl),('gamma',z.Tx/(z.Tg+z.Tl))]:
        y[k]=v
        print(k,v.round(6).tolist(),(v-z[k]).abs().max())
        assert (v-z[k]).abs().max()<.00051
    r=z.RE.map({'Gd':157.25,'Sm':150.36})
    u=np.stack([r.values,r*0+26.9815385,r*0+58.933194],axis=1)
    wt=z[['RE_wt','Al_wt','Co_wt']].values
    at=wt/u;at=100*at/at.sum(axis=1)[:,None]
    expected=u*[56,26,18];expected=100*expected/expected.sum(axis=1)[:,None]
    print('Mass to at.%',at[::2],'max deviation wt.%',abs(expected-wt).max())
    assert np.max(abs(at-[56,26,18]))<.025
    y[['RE_at','Al_at','Co_at']]=at
    y[['RE_wt_nominal','Al_wt_nominal','Co_wt_nominal']]=expected
    emit('sm_check',y)
    mask=(R/'mining/excluded.txt').read_text().splitlines()
    assert 'Al-Co-Gd'in mask and 'Al-Co-Sm'not in mask
def main():
    ce();sm()
if __name__=='__main__':main()

