"""GMR-Net composition graphs. HAGC derived only from the current training sample."""
import gzip
import json
from pathlib import Path
from functools import lru_cache
import numpy as np
from sklearn.preprocessing import StandardScaler
from scipy.special import expit

HERE=Path(__file__).resolve().parent
TABLE=json.loads(gzip.decompress((HERE/'periodic_table.json.gz').read_bytes()))


@lru_cache(maxsize=None)
def atom(s):
    """Element fields read from pymatgen's data, plus periodic system rules."""
    d=TABLE[s]
    z=d['Atomic no']
    row=np.searchsorted([2,10,18,36,54,86,118],z)+1
    rare=57<=z<=71 or 89<=z<=103
    if z<=2:
        group=1 if z==1 else 18
    elif z<=18:
        i=(z-3)%8+1
        group=i if i<=2 else i+10
    elif z<=54:
        group=(z-19)%18+1
    elif rare:
        group=3
    else:
        i=(z-55)%32+1
        group=i if i<=2 else i-14
    block=3 if rare and z not in (71,103) else 2 if 3<=group<=12 else int(group>12)
    tm=21<=z<=30 or 39<=z<=48 or z in (57,89) or 72<=z<=80 or 104<=z<=112
    metal=tm or rare or (group<=2 and z!=1) or s in 'Al Ga In Tl Sn Pb Bi'.split()
    radius=next((d[k] for k in ('Atomic radius','Atomic radius calculated','Van der waals radius')
                 if d.get(k,0)>0),0)
    return [z,d.get('X',0),radius,d['Atomic mass'],d.get('Mendeleev no',0),group,row,block,int(tm),int(metal)]


def nodeprops(a):
    return (a[:,[0,1,2,3,5,6,7,8,9]]/[100,4,2,200,18,7,3,1,1]).astype('f')


def global30(a,x):
    """Weighted global descriptors in the exact order of Table S4."""
    v=a[:,:7]
    n,L=x.shape
    Z=x@v
    D=np.sqrt((x[:,:,None]*(v[None,:,:]-Z[:,None,:])**2).sum(axis=1))
    i,j=np.triu_indices(L,1)
    w=x[:,i]*x[:,j]
    w=w/np.maximum(w.sum(1,keepdims=True),1e-40)
    return np.column_stack([np.stack([Z,D],2).reshape(n,14),np.broadcast_to(np.ptp(v[:,:5],axis=0),(n,5)),
                            -(x*np.log(x)).sum(1),w@np.abs(v[i,:5]-v[j,:5]),w@(v[i,:3]*v[j,:3]),
                            np.full(n,L),x.max(1)]).astype('f')


class Prior:
    def __init__(self,systems):
        self.symbols=tuple(sorted(set().union(*systems)))
        self.order={e:i for i,e in enumerate(self.symbols)}
        present=np.array([[e in group for e in self.symbols] for group in systems],float)
        self.count=present.T@present
        freq=self.count/len(systems)+1e-12
        marg=np.diag(freq)
        self.pmi=np.maximum(np.log(freq/np.outer(marg,marg)),0.).astype('f')
        np.fill_diagonal(self.pmi,0)
        self.scaler=StandardScaler()
        v=nodeprops(np.array([atom(s) for s in self.symbols],float))
        q=self.scaler.fit_transform(v)
        norm=np.linalg.norm(q,axis=1,keepdims=True)+1e-8
        self.phys=np.clip(q@q.T/(norm@norm.T),0,1)
        np.fill_diagonal(self.phys,0)
        h=.7*self.phys+.3*expit(self.pmi)
        self.tau=float(np.quantile(h[h>0],.7))

    @lru_cache(maxsize=128)
    def pair_tables(self,elements):
        a=np.array([atom(e) for e in elements],float)
        v=nodeprops(a)
        q=self.scaler.transform(v)
        norm=np.linalg.norm(q,axis=1,keepdims=True)+1e-8
        phys=np.clip(q@q.T/(norm@norm.T),0,1)
        pmi=np.zeros_like(phys)
        # Pairs involving an unseen element use their standardized physical
        # vector and PMI=0, never a synthetic zero fraction or a guessed count.
        loc=[j for j,e in enumerate(elements) if e in self.order]
        idx=[self.order[elements[j]] for j in loc]
        phys[np.ix_(loc,loc)]=self.phys[np.ix_(idx,idx)]
        pmi[np.ix_(loc,loc)]=self.pmi[np.ix_(idx,idx)]
        np.fill_diagonal(phys,0)
        h=.7*phys+.3/(1+np.exp(-pmi))
        # Dense layout uses destination first, source second.
        raw=np.concatenate([np.abs(a[:,None,1:4]-a[None,:,1:4]),
                            a[:,None,5:8]==a[None,:,5:8],phys[:,:,None],pmi[:,:,None]],axis=2)
        return a,v,h,raw.astype('f')

    def transform(self,elements,fractions):
        x=np.asarray(fractions,float)
        assert np.isfinite(x).all() and (x>0).all()
        n,L=x.shape
        assert tuple(elements)==tuple(sorted(elements)) and L>=2 and len(elements)==L
        a,v,h,raw=self.pair_tables(tuple(elements))
        f=x.astype('f')
        f=f/f.sum(1,keepdims=True)
        x=x/x.sum(1,keepdims=True)
        nodes=np.empty((n,L,10),'f')
        nodes[:,:,:9]=v
        nodes[:,:,9]=x
        eye=np.eye(L,dtype=bool)
        eff=h*np.sqrt(np.sqrt(f[:,:,None]*f[:,None,:]+1e-12))
        eff[:,eye]=-np.inf
        eligible=(h>=self.tau)&~eye
        candidates=np.where(eligible[None],eff,-np.inf)
        pick=np.argsort(-candidates,axis=-1)[:,:,:2]
        chosen=np.zeros_like(eff,bool)
        np.put_along_axis(chosen,pick,True,axis=2)
        chosen &= eligible
        rows,cols=np.where(~chosen.any(2))
        chosen[rows,cols,eff[rows,cols].argmax(1)]=True
        mask=chosen & chosen.transpose(0,2,1)
        missing=np.where(~mask.any(axis=(1,2)))[0]
        if len(missing):
            u,w=np.unravel_index(eff[missing].reshape(len(missing),-1).argmax(1),(L,L))
            mask[missing,u,w]=True
            mask[missing,w,u]=True
        attr=np.empty((n,L,L,11),'f')
        attr[:,:,:,:8]=raw
        attr[:,:,:,8]=f[:,None,:]
        attr[:,:,:,9]=f[:,:,None]
        attr[:,:,:,10]=np.abs(f[:,None,:]-f[:,:,None])
        edges=mask.sum((1,2))
        def avg(k):
            return (attr[:,:,:,k]*mask).sum((1,2))/edges
        def std(k):
            return np.sqrt((((attr[:,:,:,k]-avg(k)[:,None,None])**2)*mask).sum((1,2))/edges)
        stats=np.column_stack([np.full(n,L),edges,edges/L,avg(6),std(6),avg(7),std(7),
                               avg(0),avg(1),avg(3),avg(4),avg(5)]).astype('f')
        # PyG adds a self loop with mean incoming attributes, zero if isolated.
        attr*=mask[:,:,:,None]
        attr[:,eye,:]=attr.sum(2)/np.maximum(mask.sum(2,keepdims=True),1)
        mask[:,eye]=True
        return nodes,attr,mask,global30(a,x),stats


def batch(prior,systems,frac):
    """Assemble fixed-cardinality batches, preserving original row order."""
    from collections import defaultdict
    groups=defaultdict(list)
    for k,system in enumerate(systems):
        groups[tuple(system)].append(k)
    data=None
    for sy,indices in groups.items():
        tensors=prior.transform(sy,np.asarray(frac)[indices])
        if data is None:
            data=[np.empty((len(systems),)+b.shape[1:],b.dtype) for b in tensors]
        for b,a in zip(data,tensors):
            b[indices]=a
    return tuple(data)
