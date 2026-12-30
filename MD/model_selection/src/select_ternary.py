import zipfile,collections,io,re,numpy as np
a=zipfile.ZipFile('reference/AlCuZrStructures.zip')
def extract():
 f=io.BytesIO(a.read('AlCuZrDatasetTest_06072023.xyz'))
 while raw:=f.readline():
  n=int(raw); header=f.readline().decode()
  b=[f.readline().split() for i in range(n)]
  if 'Elements=AlCuZr ' not in header:continue
  z=np.array([{b'Zr':40,b'Al':13,b'Cu':29}[s[0]] for s in b])
  y=np.array([a[1:] for a in b],float); c=np.fromstring(header.split('"')[1],sep=' ').reshape(3,3)
  yield header,z,y,c
data=collections.defaultdict(list)
for h,z,y,c in extract():
 if len(z)!=108: continue
 fr=np.array([(z==e).mean() for e in [40,29,13]])
 dist=np.array([abs(fr-p).sum() for p in [[.55,.30,.15],[.45,.47,.08]]])
 idx=h.split('pyiron_id=')[1].split()[0]
 data[dist.argmin()].append((dist.min(),idx,z,y,c))
out=collections.defaultdict(list)
for key,lst in data.items():
 for dist,idx,z,y,c in sorted(lst,key=lambda x:(x[0],x[1]))[:12]:
  for k,v in dict(id=idx,z=z,xyz=y[:,:3],forces=y[:,3:],cell=c,group=f'Leimeroth_P{key+1}',dist=dist).items():out[k].append(v)
np.savez_compressed('reference/ternary.npz',**out)
