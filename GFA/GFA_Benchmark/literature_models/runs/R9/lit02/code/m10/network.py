"""Independent PyTorch implementation of the published DPN base network.

Architecture and supervision: Zhao et al., DOI 10.1088/1402-4896/ae8ac8,
YongChaoLiang/Dmax-ProtoNet (e71de357ce1efe391bbf695fc358a54f70268de4),
DPN/models_v2.py. Adaptation for LIT, CC BY-NC-SA 4.0. See README.md.
"""
import numpy as np
from torch_env import torch

nn=torch.nn
F=nn.functional


def period_graph(names):
    # The published PERIOD map stops at Nd; omitted names have no edges.
    rows=["H He","Li Be B C N O F Ne","Na Mg Al Si P S Cl Ar",
          "K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr",
          "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe",
          "Cs Ba La Ce Pr Nd"]
    columns=[[1,18],[1,2,13,14,15,16,17,18],[1,2,13,14,15,16,17,18],
             range(1,19),range(1,19),[1,2,3,3,3,3]]
    coord={el:(i,j) for i,row in enumerate(rows) for el,j in zip(row.split(),columns[i])}
    return torch.tensor([[a!=b and a in coord and b in coord and
                          (coord[a][0]==coord[b][0] or coord[a][1]==coord[b][1])
                          for b in names] for a in names],dtype=torch.float32)


class DPN(nn.Module):
    def __init__(self,names):
        super().__init__()
        self.n=len(names)
        self.embedding=nn.Embedding(self.n,128)
        self.fraction=nn.Linear(1,128)
        self.primitive=nn.Parameter(.1*torch.randn(self.n,16))
        self.bias_vec=nn.Parameter(.1*torch.randn(16))
        self.bias0=nn.Parameter(torch.zeros(1))
        self.register_buffer("edge",period_graph(names),persistent=False)
        self.context=nn.Linear(34,128)
        self.norm=nn.LayerNorm(128)
        self.query=nn.Linear(128,128)
        self.key=nn.Linear(128,128)
        self.value=nn.Linear(128,128)
        self.out=nn.Linear(128,128)
        self.alpha=nn.Parameter(torch.ones(()))
        self.first=nn.Dropout(.1)
        self.ff=nn.Sequential(nn.LayerNorm(128),nn.Linear(128,512),nn.GELU(),
                              nn.Dropout(.1),nn.Linear(512,128))
        self.gate=nn.Sequential(nn.Linear(128,32),nn.GELU(),nn.Linear(32,128),nn.Sigmoid())
        self.head=nn.Sequential(nn.LayerNorm(128),nn.Linear(128,64),nn.GELU(),
                                nn.Dropout(.1),nn.Linear(64,1),nn.Softplus())

    def laplacian(self):
        d=(self.primitive[:,None]-self.primitive).square().sum(dim=2)
        return .001*(d*self.edge).sum()/self.edge.sum().clamp_min(1.)

    def forward(self,x):
        batch=x.shape[0]
        present=x>1.e-6
        mu=x@self.primitive
        var=(x[:,:,None]*(self.primitive-mu[:,None,:]).square()).sum(1)
        s=-(x*(x+1.e-12).log()).sum(1,keepdim=True)
        feature=torch.cat([mu,var,s,present.float().mean(1,keepdim=True)],dim=1)
        el=self.embedding.weight[None,:,:]+self.fraction(x[:,:,None])
        z=torch.cat([self.context(feature).unsqueeze(1),el],dim=1)
        u=self.norm(z)
        def head(layer):
            return layer(u).reshape(batch,self.n+1,4,32).transpose(1,2)
        b=(self.primitive[:,None]-self.primitive).square()@self.bias_vec+self.bias0
        a=(head(self.query)@head(self.key).transpose(-1,-2))/(32**.5)
        a=a+self.alpha*F.pad(b,(1,0,1,0))
        active=F.pad(present,(1,0),value=True)
        attn=a.masked_fill(~active[:,None,None,:],torch.finfo(a.dtype).min).softmax(-1)
        y=(attn@head(self.value)).transpose(1,2).reshape(batch,self.n+1,128)
        z=z+self.out(self.first(y))
        z=z+self.ff(z)
        return self.head(z[:,0]*self.gate(z.mean(1)))[:,0]

    def copy_raw_reference(self,raw):
        # Fixed tensor index mapping for the two hashed archives read by assets/xlit/m10.py.
        def put(param,number):
            param.copy_(torch.tensor(raw[number].reshape(tuple(param.shape))))
        with torch.no_grad():
            for obj,k in [(self.embedding.weight,0),(self.primitive,3),
                          (self.bias_vec,4),(self.bias0,5),(self.alpha,11)]:
                put(obj,k)
            for layer,k in [(self.fraction,1),(self.context,7),(self.norm,9),
                            (self.query,12),(self.key,14),(self.value,16),(self.out,18),
                            (self.ff[0],20),(self.ff[1],22),(self.ff[4],24),
                            (self.gate[0],26),(self.gate[2],28),
                            (self.head[0],30),(self.head[1],32),(self.head[4],34)]:
                put(layer.weight,k)
                put(layer.bias,k+1)
