"""CNN reconstruction for Zhang et al. 2022. Choices not specified by the paper are in README.md."""
import os
os.environ["CUBLAS_WORKSPACE_CONFIG"]=":4096:8"
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import pandas as pd
import sklearn
from torch_env import torch
from torch import nn

# Fig. 2 (p. 2), one symbol per cell, transcribed left-to-right and top-to-bottom.
ELEMENTS="""
H He Li Be B C N O F Ne
Na Mg Al Si P S Cl Ar K Ca
Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr
Nb Mo Tc Ru Rh Pd Ag Cd In Sn
Sb Te I Xe Cs Ba La Ce Pr Nd
Pm Sm Eu Gd Tb Dy Ho Er Tm Yb
Lu Hf Ta W Re Os Ir Pt Au Hg
Tl Pb Bi Po At Rn Fr Ra Ac Th
Pa U Np Pu Am Cm Bk Cf Es Fm
""".split()
SEEDS=(20261228,20261229,20261230)
EPOCHS=5000
BATCH=128
XYZ=["x1","x2","x3"]


def prepare():
    torch.use_deterministic_algorithms(True)
    torch.backends.cudnn.benchmark=False
    torch.backends.cudnn.allow_tf32=False
    torch.backends.cuda.matmul.allow_tf32=False


def encode(symbols, values):
    if len(set(symbols))!=len(symbols) or not set(symbols)<=set(ELEMENTS):
        raise ValueError(f"Invalid or unsupported atomic species {symbols}")
    a=np.asarray(values,dtype=float)
    if (a.ndim!=2 or a.shape[1]!=len(symbols) or not np.isfinite(a).all() or
            (a<0).any() or np.any(np.abs(a.sum(1)-1)>1.e-9)):
        raise ValueError("Expected nonnegative atomic fractions summing to one")
    z=np.zeros((len(a),100),dtype=np.float32)
    z[:,[ELEMENTS.index(k) for k in symbols]]=a
    return z.reshape(-1,1,10,10)


def design(d):
    a=np.empty((len(d),1,10,10),dtype=np.float32)
    for name,indices in d.groupby("system").indices.items():
        symbols=name.split("-")
        x=d.iloc[indices][XYZ].to_numpy()
        a[indices]=encode(symbols,x)
        np.testing.assert_array_equal(a[indices],encode(symbols[::-1],x[:,::-1]))
    return a


def net():
    return nn.Sequential(
        nn.Conv2d(1,24,3),nn.ReLU(),nn.Conv2d(24,24,3),nn.ReLU(),
        nn.MaxPool2d(2),nn.Flatten(),
        nn.Linear(216,128),nn.ReLU(),nn.Linear(128,32),nn.ReLU(),nn.Linear(32,1)
    )


def check_example():
    # Article p. 4, test example Zr50Cu40Al10, plus a five-element training example.
    assert len(ELEMENTS)==len(set(ELEMENTS))==100
    np.testing.assert_array_equal(encode(ELEMENTS,np.eye(100)).reshape(100,100),np.eye(100))
    ex=encode(["Zr","Cu","Al"],[[.5,.4,.1]])[0,0]
    expected=np.zeros((10,10),dtype=np.float32)
    expected[3,9],expected[2,8],expected[1,2]=.50,.40,.10
    np.testing.assert_array_equal(ex,expected)
    np.testing.assert_array_equal(ex,encode(["Al","Cu","Zr"],[[.1,.4,.5]])[0,0])
    z=encode(["Zr","Ti","Cu","Ni","Be"],[[.412,.138,.125,.1,.225]])[0,0]
    arr=np.zeros(100,dtype=np.float32)
    arr[[39,21,28,27,3]]=[.412,.138,.125,.1,.225]
    np.testing.assert_array_equal(arr,z.ravel())
    shapes=[]
    x=torch.from_numpy(ex[None,None])
    for layer in net():
        x=layer(x)
        shapes.append(list(x.shape))
    assert shapes==[[1,24,8,8]]*2+[[1,24,6,6]]*2+[[1,24,3,3],[1,216],[1,128],[1,128],[1,32],[1,32],[1,1]]
    return dict(p4_Zr50Cu40Al10=ex.tolist(),p4_Zr41_2Ti13_8Cu12_5Ni10Be22_5=z.tolist(),
                shapes=shapes,n_parameters=sum(w.numel() for w in net().parameters()))


def fit(x,y,seed,device,epochs=EPOCHS,graph=True):
    torch.manual_seed(seed)
    nn_model=net().to(device)
    use_gpu=device=="cuda"
    tx=torch.tensor(x,dtype=torch.float32,device=device)
    ty=torch.tensor(y,dtype=torch.float32,device=device)
    # A single complete batch does not require shuffling. For larger folds the
    # last short batch is retained, with an independent reproducible permutation.
    one_batch=len(x)<=BATCH
    capture=graph and use_gpu and one_batch and epochs>=4
    opt=torch.optim.Adam(nn_model.parameters(),lr=.001,fused=use_gpu,capturable=use_gpu)
    rng=torch.Generator().manual_seed(seed)
    curve={}
    def step(a,b):
        opt.zero_grad(set_to_none=True)
        loss=nn.functional.l1_loss(nn_model(a)[:,0],b)
        loss.backward()
        opt.step()
        return loss
    def record(epoch,value):
        if epoch in [1,10,100,500,1000,2500,epochs]:
            curve[epoch]=float(value.detach().cpu())
    if capture:
        stream=torch.cuda.Stream()
        stream.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(stream):
            for i in range(1,4):
                record(i,step(tx,ty))
        torch.cuda.current_stream().wait_stream(stream)
        opt.zero_grad(set_to_none=True)
        g=torch.cuda.CUDAGraph()
        with torch.cuda.graph(g):
            current=step(tx,ty)
        for i in range(4,epochs+1):
            g.replay()
            record(i,current)
    else:
        for i in range(1,epochs+1):
            if one_batch:
                current=step(tx,ty)
            else:
                current=0.
                for subset in torch.randperm(len(tx),generator=rng).to(device).split(BATCH):
                    current+=step(tx[subset],ty[subset]).detach()*(len(subset)/len(tx))
            record(i,current)
    nsteps=epochs*((len(x)+BATCH-1)//BATCH)
    assert all(int(state["step"].item())==nsteps for state in opt.state.values())
    assert np.isfinite(list(curve.values())).all()
    return nn_model.eval(),curve


@torch.inference_mode()
def infer(model,x,device):
    z=np.concatenate([model(a.to(device))[:,0].cpu().numpy() for a in torch.from_numpy(x).split(4096)]).astype(float)
    if not np.isfinite(z).all():
        raise ArithmeticError("Nonfinite predictions")
    return z
