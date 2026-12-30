"""Exploratory supplement. Do not pool sections or use outcomes.
A single temperature and a single source per prediction. Compare points and drawn boundaries.
"""
from round9.w09.section import *
def main():
    register()
    reg,R0,V,h,r,q=get_models()
    df=reserve();X=df[E].values;u=score(X,h);code=ordercode(u)
    other=pd.read_csv(A/'other.csv');tags=pd.read_csv(A/'digitization.csv')
    dots=pd.read_csv(A/'dots1473.csv')
    assert len(other)==300 and len(dots)==10
    assert dots.symbol.value_counts().to_dict()=={'tie-line':8,'tie-triangle':2}
    rows=[];tests=[];pairs=[];support=[]
    def compare(T,nm,z,p):
        s=score(X,z);sgn=ordercode(s)
        assert abs(h-f*p-(1-f)*z).max()<1e-9
        by=[sum((code*sgn)<0),sum((code==0)&(sgn!=0)),sum((sgn==0)&(code!=0))]
        changed=sum(by);assert changed==sum(sgn!=code)
        for k,(i,j)in enumerate(combinations(range(len(u)),2)):
            if code[k]!=sgn[k]:
                pairs.append([T,nm,df.formula[i],df.formula[j],u[i]-u[j],s[i]-s[j],code[k],sgn[k]])
        # Necessary strip for any additional phase to change this solution.
        k=q+1/(sum(1/q)-1/q)
        return [changed,*by,np.max(abs(s-u))],s,k
    def point(T,nm,m):
        mm=mass(m)
        z,p,ix,w=independent(h,r,mm)
        summary,s,k=compare(T,nm,z,p)
        d2=min((mm-z)**2@q);b=np.sqrt(d2/k)
        rows.append([T,nm,len(mm),*z,*p,*(z-b),*(z+b),*summary])
        for i,v in zip(ix,w):support.append([T,nm,i,v,*mm[i]])
        return z
    for T in [1073,1173,1200,1375,1473]:
        b0=reg if T in [1200,1375]else other
        b=b0[b0.T_K.eq(T)&b0.phase.isin(['mu','Ta2'])].copy()
        G=groups(b)
        z,m,at=certify(h,q,G);p=m[4];summary,s,k=compare(T,'contours',z,p)
        assert at[1][1]=='Ta2'
        dw=np.sqrt(at[0][0]/k)
        rows.append([T,'contours',len(b),*z,*p,*(z-dw),*(z+dw),*summary])
        assert summary[0]==0 and z[2]-dw[2]>.50 and z[2]+dw[2]<.63
        if T in [1200,1375]:
            zfull,_,_=certify(h,q,groups(reg[reg.T_K==T]))
            np.testing.assert_allclose(z,zfull,atol=1e-12,rtol=0)
            b=b.merge(tags[['T_K','phase','index','detail']],on=['T_K','phase','index'],validate='one_to_one')
            marks=b[b.detail=='open_circle'][C].values
            assert len(marks)==len(b)-1
        elif T==1473:
            marks=dots[E].values
            assert np.max(abs(nearest(z,G,q)[0][0]-min((marks-z)**2@q)))>1.e-5
            assert min((marks-z)**2@q)>at[0][0]
            point(T,'upper_mu',dots[(dots.phase=='mu')&(dots.side=='upper')][E].values)
            point(T,'tie_lines',dots[dots.symbol=='tie-line'][E].values)
            point(T,'mu_only',dots[dots.phase=='mu'][E].values)
            point(T,'nodes_and_dots',np.vstack([grid(G,1),marks]))
            point(T,'fine_and_dots',np.vstack([grid(G,256),marks]))
        else:continue
        zpoints=point(T,'markers',marks)
        for i,v in enumerate(marks):
            zz,pp,idx,w=independent(h,r,mass(np.delete(marks,i,axis=0)))
            s1=score(X,zz);code1=ordercode(s1)
            tests.append([T,i,*v,*zz,sum(code1!=code),sum(code1!=ordercode(score(X,zpoints)))])
    def saveit(n,fields,v):
        b=pd.DataFrame(v,columns=fields.split());emit(n,b);return b
    a=saveit('bands','T_K case count zCo zNi zTa pCo pNi pTa Co_low Ni_low Ta_low Co_high Ni_high Ta_high changed reversed split_ties new_ties max_delta',rows)
    t=saveit('leave_marker','T_K index Co Ni Ta zCo zNi zTa changed_vs_H changed_vs_all',tests)
    saveit('changed_pairs','T_K case first second diff_H diff_H15 sign_H sign_H15',pairs)
    saveit('point_support','T_K case index weight Co Ni Ta',support)
    print(a[['T_K','case','count','zCo','Ta_low','Ta_high','changed','reversed','split_ties','new_ties']].round(5).to_string(index=False))
    print(t.groupby(['T_K','changed_vs_H','changed_vs_all']).size())
if __name__=='__main__':main()

