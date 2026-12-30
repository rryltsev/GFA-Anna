"""Auxiliary, not an Al–C–La isotherm. Nominal balance on the measured La–Al–Sb section only."""
from ..base import *
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from PIL import Image
G=D/'edge'
def run(rec=False):
 for i in range(1,7):
    path=S/f'chen112g{i}.jpg'
    with Image.open(path) as img:
        if i==4:assert img.size==(382,380)
        img.verify()
 m=js(S/'chen112.json')['message'];assert m['DOI'].lower()=='10.1016/j.jallcom.2009.12.004'and m['alternative-id']==['S0925838809025572']
 text=str(js(S/'chen112_op.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description'])
 assert all(t in text for t in ['773 K','14 single-phase','25 two-phase','12 three-phase','17.0942','5.3790'])
 v=csvrows(G/'chen_read1.csv');u=csvrows(G/'chen_read2.csv')
 z=[(t['label'],*[t[k]for k in ['Al','La','Sb']])for t in v]
 assert z==[(t['label'],*[t[k]for k in ['Al','La','Sb']])for t in u]
 def frac(x):
    a=list(map(F,x));return tuple(q/sum(a) for q in a)
 p={k:frac(q)for k,*q in z}
 p.update({f:frac([0,*w])for f,w in [('La2Sb',(2,1)),('La5Sb3',(5,3)),('La4Sb3',(4,3)),('LaSb',(1,1))]})
 p['AlSb']=frac([1,0,1])
 al=[t[0]for t in z[:9]]
 boundary=al+['AlSb','LaSb','La4Sb3','La5Sb3','La2Sb'];assert len(boundary)==len(set(boundary))==14
 def edge(k,l):return tuple(sorted((k,l)))
 border={edge(k,l)for k,l in zip(boundary,boundary[1:]+boundary[:1])}
 links={edge(*r.values())for r in csvrows(G/'primary_edges.csv')}
 other={edge(t['vertex'],b)for t in csvrows(G/'segment_check.csv')for b in t['endpoints'].split()}
 assert links==other-border and other-links=={edge('LaSb','AlSb')}
 graph=border|links
 assert len(border)==14 and len(links)==11 and len(graph)==25
 def area(i,j,k):
    a,b,c=p[i],p[j],p[k]
    return b[0]*c[1]-b[1]*c[0]+a[1]*(c[0]-b[0])+a[0]*(b[1]-c[1])
 tris=[t for t in combinations(boundary,3)if all(edge(k,l)in graph for k,l in combinations(t,2))and area(*t)]
 areas=[abs(area(*tri))for tri in tris]
 assert len(tris)==12 and sum(areas)==F(3,4)
 cover=collections.Counter(edge(a,b)for tri in tris for a,b in combinations(tri,2))
 assert set(cover)==graph and all(cover[e]==1+int(e in links)for e in graph)
 balances=[]
 for k in 'ABCDE':
    match=[]
    for i,j,l in tris:
        a=area(i,j,l);weights=(area(k,j,l)/a,area(i,k,l)/a,area(i,j,k)/a)
        assert sum(weights)==1
        if min(weights)>0:
            assert all(sum(w*p[h][t]for w,h in zip(weights,(i,j,l)))==p[k][t]for t in range(3))
            match.append([k,*map(lambda t:int(t*100),p[k]),i,j,l,*weights])
    assert len(match)==1,(k,match)
    balances+=match
 checks=[]
 for group,t in enumerate([v,u],1):
    xy={r['label']:np.array([float(r['x']),float(r['y'])])for r in t if r['x']}
    basis=np.array([[*xy[k],1.]for k in ['Al','La','Sb']])
    for k,point in xy.items():
        inv=np.linalg.solve(basis.T,[*point,1.])
        e=abs(inv-np.array(p[k],dtype=float)).max()*100
        assert e<1.05,(group,k,e)
        checks.append([group,k,*point,*p[k],*['%.6f'%x for x in inv],'%.6f'%e])
 pos=np.array([[float(t['x']),float(t['y'])]for t in v[:10]])
 moved=np.array([[float(t['x']),float(t['y'])]for t in u[:10]])
 assert abs(pos-moved).max()<=1
 phases=js(B/'phase_models.json')['structural']
 for code,mm in phases.items():
    m=mm['Al-C-La'];assert m['elements']==['Al','C','La']
    mm=dict(zip(m['phase_names'],m['phases']))
    for k in al:
        assert max(abs(np.array(mm[k])-[float(p[k][0]),0.,float(p[k][1])]))<1e-10
    assert ('Al7La3'in mm)==(code=='extended')
 save('edge/points.csv','reading site x y Al La Sb read_Al read_La read_Sb max_pct',checks,rec)
 save('edge/faces.csv','phase1 phase2 phase3 area_over_triangle',[[*t,v]for t,v in zip(tris,areas)],rec)
 save('edge/balance.csv','label Al La Sb phase1 phase2 phase3 atom_share_1 atom_share_2 atom_share_3',balances,rec)
 print('Al-La-Sb auxiliary section 773 K, fields 14, 25, 12, area',sum(areas),'largest marker error',max(float(t[-1])for t in checks),'at.%. No new site.')
if __name__=='__main__':run('--record'in sys.argv)
