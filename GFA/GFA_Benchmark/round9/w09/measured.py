"""Independent selected EPMA measurements at 400 °C. Do not reuse the values at 600 °C."""
from round9.w09.erbium import *
from itertools import combinations
def main():
    r0,v=tables();m=predict_h_phase(S1,r0,v)
    r=np.array(m['radii']);q=r/r.mean();k=q+1/(sum(1/q)-1/q)
    X=point('Er60Ni20Al20');H=np.array(m['centres']['H'])
    raw=pd.read_csv(D/'Er400_selected.csv')
    a=raw[E1].values/100
    assert len(a)==7 and raw.row.is_unique and abs(a.sum(axis=1)-1).max()<1e-10
    rows=[];active=[]
    def run(tag,g,labels):
        for i,h in enumerate(H):
            z,p,ii,w=independent(h,r,g)
            d=min((g-z)**2@q)
            radius=np.sqrt(d/k)
            val=-50*abs(z-X).sum()
            for u,j in zip(w,ii):active.append([tag,i+1,str(labels[j]),u,*g[j]])
            rows.append([tag,i+1,*p,*z,*(z-radius),*(z+radius),val,max(abs(h-(1-f)*z-f*p))])
            if tag=='measured':
                assert min(z-radius)>0
                vals=predict_h_phase(S1,r0,v,g)
                np.testing.assert_allclose(z,vals['centres']['H15'][i],atol=1e-8,rtol=0)
    labels=raw.row.values
    run('measured',a,labels)
    for i,row in enumerate(labels):
        run('omit_'+str(row),np.delete(a,i,axis=0),np.delete(labels,i))
    # Every pair of measurements for the same phase, sampled separately from other phases.
    gr=[*a];idx=list(map(str,labels))
    for group in ('tau8','tau11'):
        for i,j in combinations(raw.index[raw.phase==group],2):
            g=np.linspace(a[i],a[j],257)[1:-1]
            gr.extend(g);idx.extend([f'{labels[i]}-{labels[j]}_{n}/256'for n in range(1,256)])
    run('edges_only',np.array(gr),idx)
    df=pd.DataFrame(rows,columns='case centre pAl pEr pNi zAl zEr zNi Al_min Er_min Ni_min Al_max Er_max Ni_max score balance'.split())
    assert df.balance.max()<1e-11
    emit('Er400_centres',df)
    y=pd.DataFrame(active,columns='case centre row weight Al Er Ni'.split())
    emit('Er400_support',y)
    print(df.loc[df['case'].isin(['measured','edges_only','omit_16','omit_42']),['case','centre','Al_min','Er_min','Er_max','Ni_min','score']].round(7).to_string(index=False))
    print(y[y['case'].isin(['measured','edges_only'])].round(7).to_string(index=False))
if __name__=='__main__':main()
