"""ORCHID-Values 2026.10, 10.5281/zenodo.23735569 (CC BY 4.0).
Verify coverage and sums; a partial/secondary list is never a source of new Dmax.
"""
from round9.w11.extra import *
from round9.w11.sr import check_mix,coord,limits
from round8.strict import data
from itertools import combinations
from collections import Counter
import re
cn='Co-Nb-Ni'
def audit():
    catalog=(d/'orchSys.html').read_text(encoding='utf8')
    items=set(re.findall(r'href="([A-Z-]+).html"',catalog))
    strict=set(data()[0].system)
    reserve=set(pd.read_csv(R/'Резерв.csv',sep=';').iloc[:,0]) | set(pd.read_csv(U/'Отбор_01–10.csv',sep=';').iloc[:,0])
    rec=[]
    for s in sorted(strict|reserve):
        m=sorted(i for i in items if set(i.split('-'))==set(s.upper().split('-')))
        rec.append([s,'strict'if s in strict else 'reserve','|'.join(m)])
    t=tab('orchid_screen','system group match',rec)
    assert set(t[t.match!=''].system)=={cn,s2,s3,'B-Fe-Pr'}
    groups=[];count=0
    for p in sorted(d.glob('orc_*.json')):
        g=js(p);assert g['parts']==1 and g['licence'].startswith('CC BY')
        count+=len(g['records'])
        for (doi,prop,cls),n in sorted(Counter((r['paper_id'],r['property'],r['evidence_class'])for r in g['records']).items()):
            groups.append([g['system'],p.name,doi[4:],prop,cls,n])
    tab('orchid_sources','system file doi property evidence_class count',groups)
    print('Orchid',len(items),len(t),len(groups),count)
def extract():
    g=js(d/'orc_CoNbNi.json')
    rows=[];mix=[];sums=[];lst=[]
    for r in g['records']:
        if r['property']!='PHASE_COMPOSITION':continue
        T=r['temperature_K']
        n=r['locator']['row']
        pos=r['locator']['ref'].split('/')[-1]
        x=np.array(list(r['overall_composition'].values()))
        assert tuple(r['overall_composition'])==('CO','NB','NI')
        assert abs(x.sum()-1)<1e-6
        loc=r['id']
        q=[]
        for i,p in enumerate(r['phase_compositions'],1):
            assert tuple(p['composition'])==('CO','NB','NI')
            y=np.array(list(p['composition'].values()))
            assert abs(y.sum()-1)<1e-10 and y.min()>=0
            q.append(y)
            rows.append([loc,pos,n,i,T,r['evidence_class'],p['phase'],*y,*x])
        err,weights=check_mix(100*x,np.array(q)*100)
        mix.append([loc,pos,n,T,err,*([str(round(t,10))for t in weights]+['']*(3-len(weights))),int(err<=1.0+1e-8)])
    t=tab('Co_data','id table row i T_K evidence phase Co Nb Ni alloyCo alloyNb alloyNi',rows)
    b=tab('Co_mix','id table row T_K distance_pp w1 w2 w3 within_1pp',mix)
    assert len(t)==99 and len(b)==62
    dist=[]
    for (T,phase),f0 in t.groupby(['T_K','phase']):
        a=f0.iloc[:,7:10].values
        for i,j in combinations(range(len(f0)),2):
            err=max(abs(a[i]-a[j]))*100
            if err<=.5+1e-9:dist.append([T,phase,int(f0.row.iloc[i]),int(f0.row.iloc[j]),err])
    tab('Co_near','T_K phase row1 row2 diff_pp',dist)
    print('ORC endpoints',len(t),'near',len(dist),'within 1pp',sum(b.within_1pp))
    return t,b
def transfer(H,q,P0,idx,phnames):
    # Necessarily ||h-z||_q <= f/(1-f)*||h-a||_q for every retained phase a.
    # In ternary plane sum(d)=0 the squared dual norm for component i is
    # 1/q_i-(1/q_i)^2/sum_j(1/q_j).
    h=H[0]
    rad=f/(1-f)*np.sqrt((P0-h)**2@q)
    dual=np.sqrt(1/q-1/q**2/(1/q).sum())
    lows=h-rad[:,None]*dual
    return [[i,n,r,*lo,int(lo[0]>.15)]for i,n,r,lo in zip(idx,phnames,rad,lows)]
def geom(t,b):
    H,q=model(cn)
    assert len(H)==1 and min(H.ravel())>f
    a=pd.read_csv(R/'Резерв.csv',sep=';')
    a=a[a.iloc[:,0]==cn]
    X=np.array([coord(s,cn)for s in a.iloc[:,1]])
    assert len(a)==5 and (a.iloc[:,4].astype(float)==2).all()
    box=limits(H[0])
    assert abs(X[:,1]-.38).max()<1e-9
    assert (min(X[:,2])>box[2,1] and max(X[:,1])<box[1,0])
    props=[];support=[];bound=[];preds=[]
    def run(k,u):
        P0=np.vstack((np.eye(3),u[['Co','Nb','Ni']].values))
        ids=['Co','Nb','Ni']+[r.id+'_'+str(r.i)for r in u.itertuples()]
        phases=['Co','Nb','Ni']+list(u.phase)
        ok=np.sort(np.unique(P0.round(10),axis=0,return_index=True)[1]);pts=P0[ok]
        z,p,n,wt,it,v=test(H,q,pts)[0]
        assert (box[:,0]<=z).all()and (box[:,1]>=z).all()
        for j,wgt in zip(n,wt):support.append([k,ids[ok[j]],phases[ok[j]],*pts[j],wgt,v,it])
        score=-100*distance(X,[z])
        assert np.all(np.diff(score)>=-1e-8)
        props.append([k,len(P0),len(pts),*z,*p,min(np.diff(score)),max(np.diff(score))])
        for formula,s,v in zip(a.iloc[:,1],score,-100*distance(X,H)):
            preds.append([k,formula,v,s])
    run('vertices',t.iloc[:0])
    for T,g in t.groupby('T_K'):
        g=g.sort_values(['row','i'])
        status=b.loc[b.within_1pp==1,'id']
        prefix=str(T)
        points=g[['Co','Nb','Ni']].values
        names=[r.id+'_'+str(r.i)for r in g.itertuples()]
        bound.extend([[T,*r]for r in transfer(H,q,points,names,list(g.phase))])
        run(prefix,g)
        run(prefix+'_within1',g[g.id.isin(status)])
        for phase in sorted(set(g.phase)):run(prefix+'_omit_'+phase,g[g.phase!=phase])
    for name,cols,rows in [('Co_scenarios','case supplied unique zCo zNb zNi pCo pNb pNi min_delta max_delta',props),
                           ('Co_support','case entry phase Co Nb Ni weight loss steps',support),
                           ('Co_bounds','T_K entry phase rad lower_Co lower_Nb lower_Ni exact_by_Ni',bound),
                           ('Co_scores','case formula H H15',preds)]:
        tab(name,cols,rows)
    diffs=[]
    for i,j in combinations(range(len(X)),2):
        # x_Ni>z_Ni, z_Nb>x_Nb. d(x_i)=max(x_Ni-z_Ni,z_Nb-.38).
        # d(x_i)-d(x_j)= (min(xCo_j,zCo)-min(xCo_i,zCo)).
        lo,hi=100*np.diff(np.minimum(X[[i,j],0][:,None],box[0]),axis=0)[0]
        diffs.append([a.iloc[i,1],a.iloc[j,1],lo,hi])
    tab('Co_pairs','first second lower_delta upper_delta',diffs)
def ir950():
    h,q=model(s1)
    z=pd.read_csv(A/'Ir_950.csv').dropna(subset=['formula'])
    assert set(z.T_C)=={950}
    x=pd.read_csv(U/'inputs.csv');x=x[x.system==s1];X=x[['x1','x2','x3']].values
    rows=[];supp=[]
    for n in ('AYZ','YZ','AZ','AY'):
        y=z[z.phase.isin(list(n))]
        pts=np.vstack([np.eye(3),y[['xIr','xNi','xTa']].values])
        names=['Ir','Ni','Ta']+list(y.phase)
        sol=test(h,q,pts);Z=np.array([r[0]for r in sol])
        m=predict_h_phase(s1,*tables(),pts[3:])
        score=-100*distance(X,Z)
        assert np.max(abs(score-score_compositions(X,m,elements=s1)['H15']))<1e-7
        for i,(zz,p,ij,wt,it,v)in enumerate(sol,1):
            for j,wgt in zip(ij,wt):supp.append([n,i,*zz,*p,names[j],wgt,v])
        for form,sc in zip(x.formula,score):rows.append([n,form,sc])
    tab('Ir950_scores','subset formula score',rows)
    tab('Ir950_support','subset centre zIr zNi zTa pIr pNi pTa active weight loss',supp)
def main():
    extra();audit();geom(*extract());ir950()
if __name__=='__main__':main()
