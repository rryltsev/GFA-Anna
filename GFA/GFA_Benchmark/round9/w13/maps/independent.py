"""Independent envelope check, conditional on frozen H centres and F, q.
Feasibility by intervals in raw B at fixed W, Decimal precision and bisection.
The H15 solver and shared metric functions are not called.
"""
from local import *
from decimal import Decimal as Dec,getcontext
import itertools
getcontext().prec=55
f=Dec('.15'); m=1-f
m0=json.loads(txt('../phase_models.json'),parse_float=Dec)['h15']['core']['B-Co-W']
h,h2=m0['centres']['H']; q=m0['radii']
assert abs(sum(h)-1)<Dec('1e-15') and abs(sum(h2)-1)<Dec('1e-15')
# Remove the input binary float roundoff in the dependent coordinate.
h[1]=1-h[0]-h[2]
h2[1]=1-h2[0]-h2[2]
sample=[]
for row in read('../../w12/Dmax_fixed.csv',';'):
    if row['system']!='B-Co-W':continue
    nominal=form(row['formula'])
    x=tuple(Dec(str(nominal[s])) for s in ('B','Co','W'))
    assert all(abs(v-100*Dec(row[k]))<Dec('1e-10') for v,k in zip(x, ('x1','x2','x3')))
    assert all(v==int(v) for v in x) and sum(x)==100
    sample.append((*map(int,x),int(2*Dec(row['low'])),row['formula']))
assert len(sample)==17
sets=defaultdict(list)
for r in read('../../w12/B-Co-W_fixed.csv',';'):sets[r['Набор']].append(r['Фаза'])
for j in ('B','Co','W'):assert j in sets['core']
sets['vertices']=['B','Co','W']
sets['omit_boride']=[x for x in sets['core'] if x!='W3CoB6']
sets['replace_boride']=sets['omit_boride']+['W3CoB3']
sets['omit_WB']=[x for x in sets['core'] if x!='WB']
sets['only_boride']=sets['vertices']+['W3CoB6']
def coords(f0):
    n=form(f0)
    return tuple(Dec(str(n.get(k,0)))/Dec(str(sum(n.values()))) for k in ('B','Co','W'))
def cut(sites,u,permutation=(0,1,2)):
    # u is the fixed elemental fraction of z. Free variable x, remaining y = 1-u-x.
    i,j,k=permutation
    if u<0 or m*u>h[k]:return None
    lo=max(Dec(0),1-u-h[j]/m);hi=min(h[i]/m,1-u)
    for a in sites:
        # g(x) = ||h-z||^2 - f^2 ||a-z||^2, requirement g <= 0
        def gg(x):
            t=((i,x),(j,1-u-x),(k,u))
            return sum(q[c]*((h[c]-v)**2-f*f*(a[c]-v)**2) for c,v in t)
        c=gg(Dec(0));b=(gg(Dec(1))-gg(Dec(-1)))/2;d=(1-f*f)*(q[i]+q[j])
        delta=b*b-4*d*c
        if delta<0:return None
        v=delta.sqrt()
        lo=max(lo,(-b-v)/(2*d));hi=min(hi,(-b+v)/(2*d))
        if hi<lo:return None
    if lo>hi:return None
    return lo,hi
def extremum(sites,target,p=(0,1,2)):
    mid=h[p[2]];assert cut(sites,mid,p)
    out=Dec(target)
    for _ in range(132):
        t=(out+mid)/2
        if cut(sites,t,p):mid=t
        else:out=t
    return mid
def balance(sites,w):
    u,v=cut(sites,w)
    b=(u+v)/2
    z=[b,1-b-w,w]; product=[(k-m*l)/f for k,l in zip(h,z)]
    assert min(z+product)>=-Dec('1e-38') and abs(sum(product)-1)<Dec('1e-37')
    def loss(a):return sum(u*(v-t)**2 for u,v,t in zip(q,a,z))
    assert min(loss(a) for a in sites)>=loss(product)-Dec('1e-37')
def perf(tw,subset):
    # integer scores for w=tw/200. All knots of all pairwise differences
    # occur at integral W at.% (piecewise slopes 0 or 1).
    z=[-2*co-max(0,2*w-tw) for b,co,w,y,f0 in subset]
    val=[x[3] for x in subset];best=max(val)
    wins=0; n=0
    for i,j in itertools.combinations(range(len(val)),2):
        dx=val[i]-val[j];dz=z[i]-z[j]
        if dx==0:continue
        n+=1
        wins+=(2 if dx*dz>0 else int(dz==0))
    boundary=sorted(z)[-2]
    eligible=[i for i,r in enumerate(z) if r>=boundary]
    must=set(i for i,r in enumerate(z) if r>boundary)
    hit=[int(max(val[k] for k in pair)==best) for pair in itertools.combinations(eligible,2) if must.issubset(pair)]
    return n,wins/(2*n),sum(hit)/len(hit)
def main():
    assert min(h)>f
    assert min(h[0],h2[0])-f>m*max(q[0] for q in sample)/100
    assert max(h[1],h2[1])<m*min(q[1] for q in sample)/100
    assert h2[2]-f>m*max(q[2] for q in sample)/100
    # Recompute sufficient B guard with just B mandatory by switching indices.
    bmax=extremum([coords('B')],1,(2,1,0))
    assert h[1]-f>h2[1] and 1-bmax-h2[1]/m>max(q[2] for q in sample)/100
    reduced=[r for r in sample if r[-1] not in ('Co63W21B16','Co56W28B16')]
    result=[]
    for row in read('../envelope.csv'):
        key=row['set'];sites=[coords(t) for t in sets[key]]
        left=extremum(sites,0);right=extremum(sites,1)
        assert abs(left-Dec(row['low']))<Dec('1e-11') and abs(right-Dec(row['high']))<Dec('1e-11')
        balance(sites,left);balance(sites,right)
        # Exact knots inside [left,right], with rational representatives of every intervening open interval.
        knots=[t for t in range(101) if 100*left<=t<=100*right]
        mids=[i for i in range(100) if 100*left<i+1 and 100*right>i]
        ts=[2*t for t in knots]+[2*t+1 for t in mids]
        report=[key,len(sites),str(left)[:22],str(right)[:22],len(knots),len(mids)]
        for select,fields,n in [(sample,'Cmin Cmax hit_min hit_max',82),(reduced,'C15_min C15_max hit15_min hit15_max',56)]:
            values=[perf(t,select) for t in ts]
            assert all(x[0]==n for x in values)
            c,hits=tuple(zip(*values))[1:]
            expected=[min(c),max(c),min(hits),max(hits)]
            assert all(abs(float(row[k])-v)<1e-12 for k,v in zip(fields.split(),expected))
            report+=expected
        result.append(report)
    assert len(result)==len(sets)
    save("bounds_audit.csv",'set sites W_lo W_hi knots open_intervals Cmin Cmax hit_min hit_max C15_min C15_max hit15_min hit15_max',result)
    print('certified by independent interval method',len(result),'B guard',bmax,'W switch lower bound',1-bmax-h2[1]/m)
if __name__=='__main__':main()
