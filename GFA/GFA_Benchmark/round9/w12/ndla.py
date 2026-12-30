"""Phase geometry only. Pixel readings independent of Dmax, x and y in Fig. 8 at native resolution."""
from round9.w12.design import design,D,W,A,R,js,P,S
from round9.w12.rescan import save,rd
from round9.w12.cerr import point
from round8.strict import parse
import numpy as np,pandas as pd,sys
from PIL import Image
def formula(s,els):
    v=parse(s);assert set(v)<=set(els)
    return np.array([v.get(k,0) for k in els])/sum(v.values())
def main(record=False):
    design()
    m=js(S/'Nd.json')['message'];assert m['alternative-id']==['S0925838809015114']
    assert Image.open(S/'Nd_gr8.jpg').width==374
    V=np.array([[36.,293.],[340,293],[188,30]])
    readings=[
    ('Fe','vertex','Fe',36,293),('Ga','vertex','Ga',340,293),('Nd','vertex','Nd',188,30),
    ('Nd5Fe17','binary','Nd5Fe17',71,233),
    ('Nd2Fe17','lower','Nd2Fe17',52,265),('Nd2Fe17','upper','Nd2Fe15.57Ga1.43',75,265),
    ('Nd9Ga4','binary','Nd9Ga4',235,112),('Nd5Ga3','binary','Nd5Ga3',245,129),
    ('NdGa','binary','NdGa',264,162),('NdGa2','lower','Nd33.3Ga66.7',289,205),
    ('NdGa2','upper','Nd25.3Ga74.7',301,226),
    ('Fe3Ga','binary','Fe3Ga',112,293),('Fe6Ga5','binary','Fe6Ga5',174,293),
    ('Fe3Ga4','binary','Fe3Ga4',210,293),('FeGa3','binary','FeGa3',264,293),
    ('alpha','ternary','NdFe2Ga8',271,269),
    ('beta','lower','NdFe5.46Ga6.54',200,273),('beta','upper','NdFe4.65Ga7.35',221,273),
    ('gamma','lower','Nd6Fe13Ga',97,214),('gamma','upper','Nd6Fe12Ga2',113,214)]
    a=[];els=['Fe','Ga','Nd']
    for phase,kind,name,u,v in readings:
        p=formula(name,els)
        nd=(293-v)/263;ga=(u-36-152*nd)/304;f=np.array([1-nd-ga,ga,nd])
        a.append([phase,kind,name,*p,u,v,*f,*list(p@V),100*max(abs(f-p))])
    t=pd.DataFrame(a,columns='phase kind formula Fe Ga Nd x y figFe figGa figNd x_pred y_pred delta_pp'.split())
    assert len(t)==20 and t.phase.nunique()==16 and t.delta_pp.max()<1
    # 3 vertices + 10 binaries and 3 ternaries. Planar triangulation with 13 boundary nodes.
    n=t.phase.nunique();h=13
    assert (3*n-3-h,2*n-2-h)==(32,17)
    # Compare reported counts as diagnostics, never infer a missing compound from Euler alone.
    save(t,'Nd_773',record)
    q=rd(W/'w08/plateau.csv').set_index('base')
    a=[]
    for label,nominal,anchor,marks in [('square','Al2La','Al2La','30.8|36.5|48.5'),('circle','AlLa3','AlLa3','30.2|35.0|50.4|60.0'),('triangle','La','vertices','27.1|31.4|53.5|66.1'),('diamond','LaC2','LaC2','26.1|27.1'),('open diamond','La3Al11','Al11La3','33.8|53.5')]:
        coord=formula(nominal,['Al','C','La'])
        if anchor!='vertices':assert np.allclose(coord,formula(anchor,['Al','C','La']))
        a.append([label,nominal,marks,*coord,anchor,q.loc[anchor,'La_lo'],q.loc[anchor,'covered']])
    b=pd.DataFrame(a,columns='symbol nominal degrees Al C La anchor La_lo covered'.split())
    assert set(b[b.covered=='5'].nominal)=={'LaC2','AlLa3'}
    save(b,'La_x0',record)
    print('Nd 773 K: 16 phases including vertices, 20 landmarks. Max error',t.delta_pp.max(),'pp. La 5 assignments.')
if __name__=='__main__':main('--record'in sys.argv)
