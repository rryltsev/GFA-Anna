"""Standalone R9 Al-Co-Ho mass balance and ranking check. Plain Python. No fitting."""
from pathlib import Path
from hashlib import sha256
import csv,json,itertools,re,math
R=Path(__file__).resolve().parent
P=R.parent.parent
O=R.parent/'ho'
eps=1e-9
def read(name):
    with open(name,encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
def hfile(p):
    return sha256(p.read_bytes()).hexdigest()
reg=O/'registration.json'
assert hfile(reg)==(O/'registration.sha256').read_text().strip()
for path,digest in json.loads(reg.read_text())['sha256'].items():
    assert hfile(P/path.replace('\\','/'))==digest,path
els=['Al','Co','Ho']
def chem(f):
    groups=re.findall(r'([A-Z][a-z]?)([\d.]*)',f)
    assert ''.join(a+b for a,b in groups)==f
    x={a:float(b or 1) for a,b in groups}
    assert len(x)==len(groups) and set(x)<=set(els) and min(x.values())>0
    return tuple(x.get(a,0)/sum(x.values()) for a in els)
def vec(row,tag):
    x=tuple(float(row[tag+str(i+1)]) for i in range(3))
    assert abs(math.fsum(x)-1)<eps and min(x)>=-eps
    return x
def dist(a,b):
    return 50*math.fsum(abs(x-y) for x,y in zip(a,b))
def sign(gap):
    return 1 if gap>eps else -1 if gap<-eps else 0
def same(x,y):
    assert abs(float(x)-float(y))<eps,(x,y)
obs=[row for row in read(P/'round8/observations.csv') if row['system']=='Al-Co-Ho']
assert len(obs)==17==len(set(row['formula'] for row in obs))
for r in obs:
    same(r['low'],r['high'])
    assert dist(chem(r['formula']),vec(r,'x'))<eps
Y={r['formula']:float(r['low']) for r in obs}
pairs=[(i,j) for i,j in itertools.permutations(Y,2) if Y[i]<Y[j]]
assert len(pairs)==108
best,=[f for f,x in Y.items() if x==max(Y.values())]
points=read(O/'positions.csv')
assert len(points)==30
for row in points:
    assert dist(chem(row['formula']),[float(row[k]) for k in els])<eps
extras=[r['formula'] for r in read(R/'amendments.csv')]
assert [r['formula'] for r in points][-len(extras):]==extras
centres=read(O/'centres.csv')
assert len(centres)==32
reported={(int(q['mask']),q['obs_id']):float(q['H15']) for q in read(O/'scores.csv')}
assert len(reported)==16*17
summ={int(q['mask']):q for q in read(O/'summary.csv')}
assert len(summ)==16
base=sorted([q for q in centres if q['mask']=='0'],key=lambda q:q['centre'])
out=[]
audit=set()
for m in range(16):
    cc=sorted([q for q in centres if int(q['mask'])==m],key=lambda q:q['centre'])
    assert [c['centre'] for c in cc]==['1','2']
    expected=' + '.join(f for i,f in enumerate(extras) if m&(1<<i))
    q=summ[m]
    assert not m or q['added']==expected
    assert int(q['phases'])==23+m.bit_count()
    residual=drift=0
    for c,b in zip(cc,base):
        H,X,U=map(lambda t:vec(c,t),'hxp')
        assert c['status']=='ok' and dist(H,vec(b,'h'))<eps
        error=max(abs(17*x+3*u-20*h)/20 for h,x,u in zip(H,X,U))
        same(error,c['error'])
        assert error<1e-12
        residual=max(residual,error)
        drift=max(drift,dist(X,vec(b,'x')))
    same(drift,q['shift'])
    score={}
    for r in obs:
        f=r['formula']
        score[f]=-min(dist(chem(f),vec(c,'x')) for c in cc)
        same(score[f],reported[m,r['obs_id']])
    credits={(i,j):(sign(score[j]-score[i])+1)/2 for i,j in pairs}
    if m==0:old=credits
    count=sum(credits.values())
    better=sum(credits[p]>old[p] for p in pairs)
    worse=sum(credits[p]<old[p] for p in pairs)
    audit.update((m,i,j,old[i,j],credits[i,j]) for i,j in pairs if old[i,j]!=credits[i,j])
    first=1+sum(sign(a-score[best])==1 for a in score.values())
    last=first-1+sum(sign(a-score[best])==0 for a in score.values())
    hit=min(1,max(0,3-first)/(last-first+1))
    top2='|'.join(f for f in sorted(score,key=score.get,reverse=True) if sum(sign(a-score[f])==1 for a in score.values())<2)
    for k,w in [('pairs',len(pairs)),('C',count/len(pairs)),('correct',count),('delta_pp',(count-sum(old.values()))*100/len(pairs)),('better',better),('worse',worse),('Hit2',hit)]:
        same(q[k],w)
    out.append([m,expected,count,len(pairs),count/len(pairs),best,first,last,hit,top2,residual,better,worse,drift])
changes=read(O/'changed.csv')
assert len(audit)==len(changes)
assert audit=={(int(r['mask']),r['lower'],r['higher'],float(r['old']),float(r['new'])) for r in changes}
with (R/'validation.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f)
    w.writerow('mask added correct pairs C leader rank_first rank_last Hit2 top2_including_ties max_error better worse drift'.split())
    w.writerows(out)
print('verified',len(out),'masks;',len(reported),'scores;',len(audit),'pair changes; max mass error',max(x[10] for x in out))
for m in (0,1,2,4,5,15): print(out[m][:10])
