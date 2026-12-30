"""Retrospective certificate for a Gd-rich series outside the strict cohort."""
from round9.w11.gdplan import *
from round9.w11.sr import coord,limits
from itertools import combinations
def main():
    gdplan()
    s='Al-Fe-Gd'
    a=pd.read_csv(R/'Резерв.csv',sep=';')
    a=a[a.iloc[:,0]==s]
    names=list(a.iloc[:,1])
    assert list(a.iloc[:,2].astype(float))==[2,1,1]
    X=np.array([coord(z,s)for z in names])
    H,q=model(s)
    assert len(H)==2
    lo,hi=np.array([limits(v)for v in H]).transpose(2,0,1)
    # all Gd-rich points have excess Fe and Gd relative to the second centre, deficient Al.
    assert np.all(X[:,0]<lo[1,0])and np.all(X[:,1:]>hi[1,1:])
    # distance to the first >= deficit of Gd there.
    r=X[:,2]-hi[0,2]
    u=hi[1,0]-X[:,0]
    assert min(r-u)>0
    tab('Gd_box','centre Al_min Fe_min Gd_min Al_max Fe_max Gd_max',[[i+1,*a,*b]for i,(a,b)in enumerate(zip(lo,hi))])
    tab('Gd_distance','formula min_d1 max_d2 min_margin lower_score upper_score',[[nm,x,y,x-y,-100*y,100*(a[0]-lo[1,0])]for nm,x,y,a in zip(names,r,u,X)])
    pairs=[]
    for i,j in combinations(range(len(X)),2):
        pairs.append([names[i],names[j],int(float(a.iloc[i,2])),int(float(a.iloc[j,2])),round(100*(X[j,0]-X[i,0]),7)])
    tab('Gd_pairs','first second D1 D2 H15_second_minus_first',pairs)
    rows=[];support=[]
    fields={}
    for file in ['Gd773','Gd773_options']:
        z=pd.read_csv(A/(file+'.csv'))
        for n,k in z.groupby('phase'):
            fields[n]=np.array([coord(m,s)for m in k.formula])
            assert np.abs(fields[n]-k.iloc[:,5:8].values.astype(float)).max()<1e-7
    labels=['vertices','tau1','tau1 tau2','tau1 tau2_abstract','lambda','tau1 tau2 lambda','tau1 tau2_abstract lambda','lambda_old Fe2Gd_old Al2Gd_old']
    for label in labels:
        for gran in [1,100,500]:
            g=list(np.eye(3));tags=s.split('-')
            for phase in label.split():
                if phase=='vertices':continue
                y=fields[phase]
                line=y if len(y)==1 else np.linspace(y[0],y[1],gran+1)
                g.extend(line);tags.extend([phase]*len(line))
            pts=np.array(g)
            idx=np.sort(np.unique(pts.round(10),axis=0,return_index=True)[1])
            pts=pts[idx];sol=test(H,q,pts);Z=np.array([t[0]for t in sol])
            score=-100*distance(X,Z)
            assert max(abs(score-100*(X[:,0]-Z[1,0])))<1e-8
            if gran==1 and len(pts)>3:
                m=predict_h_phase(s,*tables(),pts[3:])
                assert max(abs(score-score_compositions(X,m,elements=s)['H15']))<1e-6
            for j,(z,p,n,wt,it,v)in enumerate(sol,1):
                for t,y in zip(n,wt):support.append([label,gran,j,*z,*p,tags[idx[t]],*pts[t],y,it,v])
            rows.append([label,gran,len(g),len(pts),*Z.ravel(),*score])
    tab('Gd_scenarios','fields intervals count unique Al1 Fe1 Gd1 Al2 Fe2 Gd2 S1 S2 S3',rows)
    tab('Gd_support','fields intervals centre zAl zFe zGd pAl pFe pGd phase Al Fe Gd weight steps loss',support)
    print('Gd separation',min(r-u),'deltas',[u[-1]for u in pairs])
if __name__=='__main__':main()
