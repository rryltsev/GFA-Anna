"""Local-only inputs. Reduce the four R9 map archives to auditable cutoffs and nearest-cell diagnostics."""
from pathlib import Path
from collections import defaultdict
from contextlib import ExitStack
import argparse,csv,json,math
import numpy as np

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def emit(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def load_areas(src):
    allrows={}
    stages={}
    orig=0
    for j in range(1,5):
        folder=src/('lit0'+str(j))
        for r in read(folder/'area.csv'):
            orig+=1
            k=r['system'],r['model_id'],int(r['cells']),r['mode'],float(r['q'])
            z=k+(int(r['threshold']),)
            if z in allrows and allrows[z]!=r:raise ValueError(('different',z))
            allrows[z]=r
            stages[k]=j
    print('Area rows, unique, duplicates',orig,len(allrows),orig-len(allrows))
    return allrows,stages
def run(src,dest):
    dest.mkdir(parents=True,exist_ok=True)
    archive,stages=load_areas(src)
    labels=defaultdict(list)
    for r in read(src/'lit04/labels.csv'):labels[r['system']].append(r)
    centres=json.loads((src/'lit04/centres.json').read_text('utf8'))
    centers=[]
    cuts=[]
    samples=[]
    counts=[]
    incomplete={}
    for j in range(1,5):
        for r in read(src/f'lit0{j}/area_missing.csv'):
            k=r['system'],r['model_id'],r['cells']
            if k in incomplete:assert incomplete[k]==r
            incomplete[k]=r
    emit(dest/'missing.csv',[incomplete[k] for k in sorted(incomplete)])
    for s in sorted(labels):
        for m in ('H','W','H15'):
            c=centres[s]['centres'].get(m)
            if not c:continue
            assert len(c)==2 and '-'.join(centres[s]['elements'])==s
            for h,row in enumerate(c,1):centers.append(dict(system=s,model_id=m,center=h,x1=row[0],x2=row[1],x3=row[2]))
        for n in (100,200,400):
            with ExitStack() as stack:
                maps={j:stack.enter_context(np.load(src/f'lit0{j}/maps/{s}_{n}.npz',allow_pickle=False)) for j in range(1,5)}
                f=maps[4]['fractions']
                assert f.shape==(n*n,3) and np.allclose(f.sum(1),1,atol=1e-13,rtol=0)
                for j in range(1,4):np.testing.assert_allclose(f,maps[j]['fractions'],atol=1e-14,rtol=0)
                # Integer lattice in units 1/(3n). Squared Euclidean distance in
                # barycentric coordinates is proportional to planar squared distance.
                lattice=np.rint(f*(3*n))
                assert np.max(abs(lattice-f*(3*n)))<1e-9
                near={}
                for r in labels[s]:
                    x=np.array([float(r[v]) for v in ('x1','x2','x3')])
                    d=((lattice-x*3*n)**2).sum(1)
                    idx=np.flatnonzero(d<=d.min()+1e-9)
                    near[r['obs_id']]=idx
                    assert 1<=len(idx)<=6
                    counts.append(dict(system=s,cells=n*n,obs_id=r['obs_id'],centroids=len(idx),
                                       distance_atpct=math.sqrt(float(d.min())/2)*100/(3*n)))
                by=defaultdict(list)
                for k in stages:
                    if k[0]==s and k[2]==n*n and k[3]!='list':by[k[1]].append(k)
                for m,keys in sorted(by.items()):
                    j=stages[keys[0]]
                    assert all(stages[z]==j for z in keys)
                    if j==1 and m not in maps[1].files:
                        side='M13' if m.startswith('M13_') else 'Z23'
                        with np.load(src/f'lit01/maps/{side}_{s}_{n}.npz',allow_pickle=False) as extra:
                            z=extra[m].astype(float)
                    else:z=maps[j][m].astype(float)
                    assert len(z)==n*n and np.isfinite(z).all()
                    if m in ('H','H15','W'):
                        centers_arr=np.array(centres[s]['centres'][m])
                        score=-100*np.min(np.max(np.abs(f[:,None,:]-centers_arr),axis=2),axis=1)
                        np.testing.assert_allclose(z,score,atol=1e-9,rtol=0)
                    eps=0 if m in ('gamma1','gamma2','gamma3','gamma3_clip','entropy') else 1e-9
                    for k in sorted(keys):
                        r=archive[k+(5,)]
                        mode,q=k[-2:]
                        cut=float(r['cut'])
                        if mode=='area':
                            budget=round(q*n*n)
                            raw=np.partition(z,len(z)-budget)[len(z)-budget] if q<1 else -math.inf
                            assert raw==cut,(k,raw,cut)
                        else:
                            assert mode=='mask' and cut==.5
                            budget=round(q*n*n)
                        gt=int(np.sum(z>cut+eps))
                        eq=int(np.sum((z>=cut-eps)&(z<=cut+eps)))
                        weight=(budget-gt)/eq if eq else 1.
                        assert 0<=weight<=1 and abs(gt+weight*eq-q*len(z))<1e-8
                        assert abs(float(r['boundary_weight'])-weight)<1e-10,(k,weight,r)
                        cuts.append(dict(system=s,model_id=m,cells=n*n,mode=mode,q=q,cut=cut,above=gt,tied=eq,
                                         weight=weight,stage=j))
                        if mode=='area' and q==.2:
                            for i,ix in near.items():
                                g=z[ix]
                                prob=np.where(g>cut+eps,1.,np.where(g<cut-eps,0.,weight))
                                samples.append(dict(model_id=m,cells=n*n,obs_id=i,mean=float(prob.mean()),
                                                    minimum=float(prob.min()),maximum=float(prob.max())))
        print(s,len(cuts),flush=True)
    for name,items in [('centres',centers),('grid',cuts),('nearest',samples),('locations',counts)]:
        emit(dest/(name+'.csv'),items)
    print('OK',len(cuts),len(samples),len(counts))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    opts=ap.parse_args()
    run(opts.input,opts.out)
