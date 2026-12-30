"""Separate empirical tie data from formulae and hypotheses on the unmeasured Sr-rich side."""
from round9.w11.plan import *
from round9.w10.rank import limits
from scipy.optimize import linprog
from itertools import combinations
import pymupdf as pdf,re
def coord(v,s):
    y=parse(v);assert set(y)<=set(s.split('-'))
    return np.array([y.get(k,0)for k in s.split('-')])/sum(y.values())
def check_mix(x,y):
    # Minimax deviation in at.% between weighed mean of measured phases and nominal alloy.
    L=len(y)
    u=np.vstack((y.T,-y.T))
    r=linprog(np.r_[np.zeros(L),1],A_ub=np.column_stack((u,-np.ones(6))),b_ub=np.r_[x,-x],
              A_eq=[np.r_[np.ones(L),0]],b_eq=[1],bounds=(0,None),method='highs')
    assert r.success and abs(r.fun-max(abs(x-r.x[:-1]@y)))<1e-7
    return r.fun,r.x[:-1]
def source():
    with pdf.open(d/'Sr15.pdf') as c:
        t=[' '.join(c[i].get_text().split())for i in (3,4)]
    t2=t[0].split('Table 2 Equilibrium')[1].split(' J Mater Sci')[0]
    t3=t[1].split('Table 3 Equilibrium')[1].split(' * The values')[0]
    for i,r in enumerate(re.findall(r'\bA\d+\*? Mg\S+ \S+(?: (?:\d+\.\d+|–)){9}',t3),1):
        a,b,p,*v=r.split()
        assert a.strip('*')=='A'+str(i)
        yield 3,a,'corrected EDS'if '*' in a else 'EPMA',b,p.split('/'),[float(k)for k in v if k!='–']
    assert i==23
    for j,x in enumerate(t2.split('D1 (')[1].split('D2 ('),1):
        p=x.split(') ',1)[1].replace('hcp (Mg)','hcp')
        for k,r in enumerate(re.findall(r'\S+(?: (?:\d+\.\d+|–)){9}',p),1):
            a,*v=r.split()
            yield 2,f'D{j}.{k}','EDS','',a.strip('/—').split('/'),[float(h)for h in v if h!='–']
        assert k==[9,5][j-1]
def results():
    rows=[];mix=[];key=[];diff=[];coords={}
    for tn,n,method,b,ph,v in source():
        assert len(ph)in (2,3)and len(v)==3*len(ph)
        obs=np.array(v).reshape(-1,3)[:,[0,2,1]]
        yy=[]
        for k,(p,u)in enumerate(zip(ph,obs),1):
            ss=u.sum();a=p.replace('Mg11-ySryZn','Mg11-yZnySr')
            item=n+'.'+str(k)
            norm=u/ss
            issue='as printed'
            if a!=p:
                assert n=='A15*'
                issue='phase spelling as inferred from text and chemistry'
            if n=='D1.6':issue='bad sum or conflicting phase identity'
            if n=='D2.3':issue='row with bad sum'
            if n=='D2.1':issue='incomplete equilibrium reported p7640'
            if n=='A7' and k==1:issue='99 at percent'
            assert (ss>98 and ss<102)or issue.startswith(('bad','row'))
            ok=(issue in ('as printed','phase spelling as inferred from text and chemistry'))and abs(ss-100)<.15
            yy.append(norm*100)
            if ok:
                (key if tn==3 else diff).append((item,a,norm))
                coords.setdefault(a,[]).append(norm)
            rows.append([tn,7637+tn,n,method,b,k,p,a,*u,round(ss,6),issue,int(ok),*([str(round(j,12))for j in norm]if ok else ['','',''])])
        if b:
            x=coord(b,s2)*100
            err,wgt=check_mix(x,np.array(yy))
            r=max(abs(obs.sum(1)-100))
            mix.append([n,b,round(r,6),err,*[str(round(v,9))for v in wgt],*(['']*(3-len(wgt))),int(err<=1e-6),int(err<=1.+1e-6 and r<.15)])
    assert len(mix)==23
    a=tab('Sr_table','table page sample method nominal position printed interpreted Mg Sr Zn total note primary_scenario xMg xSr xZn',rows)
    b=tab('Sr_mix','sample formula max_sum_error_pp hull_error_pp w1 w2 w3 closes within_1pp_and_sum',mix)
    rows=[]
    for cmp,arr in sorted(coords.items()):
        v=np.array(arr)
        for i,e in enumerate(s2.split('-')):
            rows.append([cmp,e,len(v),len(np.unique(v.round(9),axis=0)),100*min(v[:,i]),100*max(v[:,i])])
    tab('Sr_ranges','phase element n unique min_pp max_pp',rows)
    print('Sr',len(a),len(key),len(diff),len(coords),sum(b.closes),sum(b.within_1pp_and_sum))
    return key,diff,set(b[b.within_1pp_and_sum==1]['sample'])
def geom():
    H,q=model(s2)
    target='Sr60Mg18Zn22';X=coord(target,s2)[None,:]
    assert target in list(pd.read_csv(R/'Резерв.csv',sep=';').iloc[:,1])
    key,diff,near=results()
    codes=[s2.split('-')[k] for k in range(3)]
    def nominal(names):return [('formula',n,coord(n,s2))for n in names.split()]
    endpoints=nominal('Mg44Zn21Sr35 Mg20Zn62Sr18 Mg55Zn43Sr2')
    sides=nominal('Mg17Sr2 Mg38Sr9 Mg23Sr6 Mg2Sr Mg12Zn13 Mg2Zn3 MgZn2 Mg2Zn11 Zn2Sr Zn5Sr Zn13Sr')
    srzn=nominal('ZnSr')
    def segment(a,x0,x1,b,m):
        return [('scenario',a,np.array([100-b-t,b,t])/100.)for t in np.linspace(x0,x1,m+1)]
    def bands(m,formula=False):
        y=[4.7/12*100,9/12*100,100/12]if formula else [42.,84.2,8.]
        return (segment('Mg15-xZnxSr3',1.3,58.8,16.7,m)+segment('Mg11-yZnySr',*y,m)+
                segment('Mg17Sr2',0,20.2,10.7,m)+segment('Mg23Sr6',0,12.4,20,m))
    rec=[];support=[]
    def scenario(k,v):
        lst=nominal('Mg Sr Zn')+v
        P0=np.array([x for _,_,x in lst])
        ii=np.sort(np.unique(P0.round(10),axis=0,return_index=True)[1]);pts=P0[ii]
        sol=test(H,q,pts)
        Z=np.array([u[0]for u in sol])
        score=-100*distance(X,Z)[0]
        rec.append([k,len(P0),len(pts),*Z.ravel(),-100*distance(X,H)[0],score])
        for j,(z,y,n,wt,r,L)in enumerate(sol,1):
            for p,a in zip(n,wt):
                idx,cmp,x=lst[ii[p]]
                support.append([k,j,*z,*y,idx,cmp,*x,a,r,L])
        if 3<len(pts)<=18:
            b=predict_h_phase(s2,*tables(),pts[3:])
            assert abs(score-score_compositions(X,b,elements=s2)['H15'][0])<1e-7
    for k,v in [('pure',[]),('binary',sides),('line',sides+endpoints),('key',key),
                ('within1',[a for a in key if a[0].split('.')[0]in near]),('key+D',key+diff),
                ('all',key+diff+sides+endpoints),('all+reported',key+diff+sides+endpoints+bands(1)),
                ('nominal_limits',sides+endpoints+bands(1,True))]:
        scenario(k,v);scenario(k+'+ZnSr',v+srzn)
    for m in [120,1200]:
        for h in [True,False]:
            for yn in [False,True]:
                scenario(('formula'if h else 'empirical')+str(m)+('+ZnSr' if yn else ''),sides+endpoints+bands(m,h)+(srzn if yn else []))
    t=tab('Sr_scores','case supplied unique zMg1 zSr1 zZn1 zMg2 zSr2 zZn2 H H15',rec)
    tab('Sr_support','case centre zMg zSr zZn pMg pSr pZn entry phase Mg Sr Zn weight steps loss',support)
    print('Sr H15 range',min(t.H15),max(t.H15))
def calcium():
    a=pd.read_csv(U/'maps/crossref.csv')
    X=np.array([coord(v,s3)for v in a.formula])
    assert len(X)==13 and np.all(pd.isna(a.Dmax))
    H,q=model(s3)
    boxes=np.array([limits(h)for h in H])
    assert min(H.ravel())>f
    assert X[:,1].min()>max(boxes[:,1,1]) and np.all(X[:,[0,2]].max(0)<boxes[:,[0,2],0].min(0))
    sol=test(H,q,np.eye(3))
    Z=np.array([r[0]for r in sol])
    lo=100*(max(boxes[:,1,0])-X[:,1]);hi=100*(max(boxes[:,1,1])-X[:,1])
    rows=[]
    for i,r in enumerate(a.itertuples()):
        rows.append([r.row,r.formula,*X[i],-100*distance(X,H)[i],lo[i],hi[i],-100*distance(X,Z)[i]])
    tab('Ca_balance','row formula Ca Mg Ni H lower_H15 upper_H15 vertices_H15',rows)
    pairs=[]
    for i,j in combinations(range(len(a)),2):
        dx=100*(X[i,1]-X[j,1])
        for z in [H,Z]:assert abs(100*(distance(X,z)[i]-distance(X,z)[j])-dx)<1e-9
        pairs.append([a.formula.iloc[i],a.formula.iloc[j],dx,int(abs(dx)<1e-9)])
    tab('Ca_pairs','first second predicted_second_minus_first tie',pairs)
    print('Ca',len(pairs),'ties',sum(a[-1]for a in pairs))
def main():
    prereg();geom();calcium()
if __name__=='__main__':main()
