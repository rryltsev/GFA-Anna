"""Topology check, independent of the H model. Phase labels, not ternary tie-triangle coordinates."""
from collections import Counter
from itertools import combinations
from round9.w09.plan import *
common=[
['alpha','alpha_p','gamma'],['alpha','alpha_p','Ni2Ta'],
['alpha_p','alpha_pp','gamma'],['alpha_p','alpha_pp','lambda'],
['alpha_p','lambda','mu'],['alpha_p','mu','Ni2Ta']]
additional=[['alpha_pp','gamma','lambda'],['gamma','lambda','lambda_p']]
def main():
    df=pd.read_csv(A/'polygons.csv')
    rows=[];fields=[]
    for T,b in df.groupby('T_K'):
        faces=common+(additional if T==1375 else [])
        def pair(a,b):return tuple(sorted((a,b)))
        boundary=Counter();interior=Counter()
        for c in ['xCo','xNi','xTa']:
            seq=list(b[b[c]==0].groupby('phase').xTa.mean().sort_values().index)
            assert len(seq)==(1 if c=='xTa'else 6)
            boundary.update(pair(v,w)for v,w in zip(seq,seq[1:]))
            fields.append([T,c+'=0','|'.join(seq)])
        for tri in faces:
            fields.append([T,'tie_triangle','|'.join(tri)])
            interior.update(pair(v,w)for v,w in combinations(tri,2))
        adj=boundary+interior
        assert set(v for p in adj for v in p)==set(b.phase)
        assert set(adj.values())=={2}
        for a1,a2 in sorted(adj):
            rows.append([T,a1,a2,boundary[a1,a2],interior[a1,a2]])
        n=b.phase.nunique();m=len(adj);t=len(faces);k=sum(boundary.values())
        assert n-m+t==1 and 2*m==3*t+k and t==2*n-2-k
        print(T,'N,m,t,b',n,m,t,k)
    emit('fields',pd.DataFrame(fields,columns=['T_K','type','phases']))
    emit('binary_and_ternary',pd.DataFrame(rows,columns=['T_K','first','second','binary','triangles']))
if __name__=='__main__':main()
