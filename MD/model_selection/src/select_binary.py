from pathlib import Path
import numpy as np,zipfile,re,hashlib,collections
p=Path('reference/2-component.zip')
assert hashlib.md5(p.read_bytes()).hexdigest()=='5b20f675191be85988eaa49211b01060'
a=zipfile.ZipFile(p)
out=collections.defaultdict(list)
for pair in ('AlNi','CuZr','NiZr','AlCu','AlZr'):
    x=a.read('2-component/'+pair+'.xyz').splitlines()
    d=collections.defaultdict(list)
    idx=0
    for i,b in enumerate(x):
        if not b.startswith(b'lattice'):continue
        idx+=1
        n=int(x[i-1])
        if n!=108:continue
        c=np.fromstring(b.split(b'"')[1],sep=' ').reshape(3,3)
        if np.max(abs(c/np.mean(np.diag(c))-np.eye(3)))>.001:continue
        z=np.array([{b'Zr':40,b'Al':13,b'Cu':29,b'Ni':28}[s.split()[0]] for s in x[i+1:i+1+n]])
        count=(z==min(z)).sum()
        if count not in ([44,65] if pair in ['NiZr','CuZr'] else [22]):continue
        vir=np.fromstring(b.split(b'"')[3],sep=' ').reshape(3,3)
        p0=np.trace(vir)/3/np.linalg.det(c)*160.21766208
        if abs(p0)>10:continue
        arr=np.array([s.split()[1:] for s in x[i+1:i+1+n]],float)
        d[count].append((idx,arr,z,c,p0))
    for count,frames in d.items():
        print(pair,count,len(frames))
        for idx,arr,z,c,p0 in sorted(frames,key=lambda f:abs(f[-1]))[:12]:
            for k,v in dict(id=f'{pair}_{idx}',group=pair,xyz=arr[:,:3],forces=arr[:,3:],z=z,cell=c,pressure=p0).items():out[k].append(v)
np.savez_compressed('reference/binary.npz',**out)
