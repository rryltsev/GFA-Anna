"""Each edge independently. None of the lists represents an Ag-Nb-Ni section."""
from round9.w10.plan import *
from round9.w10.rank import distance
from round9.w03.yb import direct
def main():
    registration();R0,V=tables()
    a=inputs();a=a[a.system==s1];X=a.iloc[:,2:5].values
    A0,B0,C0,E=[pd.read_csv(A/(name+'.csv'))for name in ['Nb-Ni-Sb','Nb-Ni-Sb_options','binary_options','AgNi_only']]
    def onedge(a):
        return a[(a.xSb==0)&~a.kind.isin(['vertex','sample_point'])]
    a0=onedge(A0);assert set(a0.phase)=={'mu','NbNi3'}
    b0=onedge(B0);c0=onedge(C0)
    def mu(u,n):return u[u.phase.eq(n)]
    out=[];centres=[]
    for name,b in [('1070_endpoints',a0),('1070_legacy',pd.concat([a0[a0.phase=='NbNi3'],mu(b0,'mu_legacy')])),
                  ('1074_edge',mu(b0,'mu_1074_expt')),('1073.15_edge',c0[c0.T_K==1073.15]),('1173.15_edge',c0[c0.T_K==1173.15]),
                  ('1023_edge',E[E.T_K==1023])]:
        assert len(b.T_K.unique())==1 and 'mu_Nb_rich'not in set(b.phase)
        g=b[['xAg','xNb','xNi']].values if 'xAg'in b else np.column_stack([np.zeros(len(b)),b.xNb,b.xNi])
        assert len(g)>=2 and max(abs(g.sum(1)-1))<1e-9
        m=predict_h_phase(s1,R0,V,g)
        H=np.array(m['centres']['H']);r=np.array(m['radii']);Z=np.array(m['centres']['H15'])
        pts=np.vstack([g,np.eye(3)])
        for j,h in enumerate(H):
            z,p,n,w=direct(h,pts,r)
            assert max(abs(z-Z[j]))<1e-7
            centres.append([name,j+1,*z,*p,len(g)])
        score=-100*distance(X,Z)
        assert max(abs(score-100*(X[:,0]-Z[0,0])))<1e-8
        assert max(abs(score-score_compositions(X,m,elements=s1)['H15']))<1e-8
        out.append([name,*score,*np.subtract(score[1:],score[0])])
    emit('Ag_control',pd.DataFrame(out,columns='edge Ag03125 Ag09375 Ag1875 Ag3125 delta2 delta3 delta4'.split()))
    emit('Ag_centres',pd.DataFrame(centres,columns='edge centre zAg zNb zNi pAg pNb pNi count'.split()))
    print('Ag',len(out),'edge tests')
if __name__=='__main__':main()
