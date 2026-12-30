"""Dense fixed-cardinality implementation of GMR-Net's PyG + Mamba encoder."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import math
import pandas as pd
import sklearn
from torch_env import torch
nn=torch.nn
F=nn.functional


class GAT(nn.Module):
    """One head. Corresponds to PyG GATv2Conv(add_self_loops=True, edge_dim=11)."""
    def __init__(self,width):
        super().__init__()
        self.att=nn.Parameter(torch.empty(1,1,32))
        self.bias=nn.Parameter(torch.zeros(32))
        self.lin_l=nn.Linear(width,32)
        self.lin_r=nn.Linear(width,32)
        self.lin_edge=nn.Linear(11,32,bias=False)
        for m in [self.lin_l,self.lin_r,self.lin_edge]:
            nn.init.xavier_uniform_(m.weight)
        nn.init.xavier_uniform_(self.att[0])

    def forward(self,x,e,mask):
        src=self.lin_l(x)
        dst=self.lin_r(x)
        joint=dst[:,:,None]+src[:,None]+self.lin_edge(e)
        scores=(F.leaky_relu(joint,.2)*self.att).sum(-1)
        alpha=F.dropout(torch.softmax(scores.masked_fill(~mask,-torch.inf),-1),.2,self.training)
        return torch.bmm(alpha,src)+self.bias


class Block(nn.Module):
    def __init__(self,width):
        super().__init__()
        self.gat=GAT(width)
        self.bn=nn.BatchNorm1d(32)
        self.res=nn.Identity() if width==32 else nn.Linear(width,32)

    def forward(self,x,e,mask):
        y=self.gat(x,e,mask)
        y=F.relu(self.bn(y.flatten(0,1))).view_as(y)
        return F.dropout(y,.2,self.training)+self.res(x)


class Mamba(nn.Module):
    """Reference recurrence. Separate trajectories for each sample and channel."""
    def __init__(self):
        super().__init__()
        self.in_proj=nn.Linear(32,192,bias=False)
        self.conv1d=nn.Conv1d(96,96,2,groups=96,padding=1)
        self.x_proj=nn.Linear(96,66,bias=False)
        self.dt_proj=nn.Linear(2,96)
        nn.init.uniform_(self.dt_proj.weight,-2**-.5,2**-.5)
        with torch.no_grad():
            dt=torch.exp(torch.rand(96)*math.log(100)+math.log(.001))
            self.dt_proj.bias.copy_(dt+torch.log(-torch.expm1(-dt)))
        self.A_log=nn.Parameter(torch.arange(1,33,dtype=torch.float32).log().repeat(96,1))
        self.D=nn.Parameter(torch.ones(96))
        self.out_proj=nn.Linear(96,32,bias=False)

    def forward(self,h):
        x,gate=self.in_proj(h).chunk(2,dim=-1)
        kernel=self.conv1d.weight[:,0]
        # Depthwise, causal two-tap convolution, no padding to the right.
        v=F.silu(x*kernel[:,1]+F.pad(x[:,:-1],(0,0,1,0))*kernel[:,0]+self.conv1d.bias)
        step,B,C=self.x_proj(v).split((2,32,32),dim=-1)
        dt=F.softplus(self.dt_proj(step))
        A=-torch.exp(self.A_log)
        u=dt*v
        seq=[]
        for j in range(h.size(1)):
            drive=u[:,j,:,None]*B[:,j,None,:]
            if j==0:
                state=drive
            else:
                state=state*torch.exp(dt[:,j,:,None]*A)+drive
            seq.append((state*C[:,j,None,:]).sum(-1))
        return self.out_proj((torch.stack(seq,1)+self.D*v)*F.silu(gate))


class GraphModel(nn.Module):
    def __init__(self):
        super().__init__()
        self.encoder=nn.Module()
        self.encoder.blocks=nn.ModuleList([Block(10),Block(32)])
        self.agg=nn.Module()
        self.agg.m=Mamba()
        self.agg.attn=nn.Sequential(nn.Linear(32,64),nn.Tanh(),nn.Linear(64,1))
        self.head=nn.Sequential(nn.Linear(62,64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,1))

    def forward(self,x,e,mask,z):
        for block in self.encoder.blocks:
            x=block(x,e,mask)
        h=F.dropout(self.agg.m(x),.2,self.training)
        weights=torch.softmax(self.agg.attn(h),1)
        g=(weights*h).sum(1)
        return self.head(torch.cat((g,z),1)).flatten(),g


def tensors(batch,device='cpu'):
    return tuple(torch.as_tensor(a,device=device) for a in batch)
