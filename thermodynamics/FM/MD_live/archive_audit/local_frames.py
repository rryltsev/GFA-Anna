from frames import *
import io,re,zipfile
from collections import defaultdict
D=F/'production/r10'
registry=load(D/'assets.json')
groups=defaultdict(dict)
for name,r in registry.items():
    if r['last']<50000:continue
    path=W/'D_assets'/name
    assert sha(path)==r['sha256']
    with zipfile.ZipFile(path) as z:
        for key in z.namelist():
            if not re.fullmatch(r'[^/]+/r[123]/s\d+.npz',key):continue
            sid,rep,chunk=key.split('/')
            if int(chunk[1:-4])<50000:continue
            key2=(sid,rep)
            assert chunk not in groups[key2]
            groups[key2][chunk]=(path,key)
out=[];history=[]
for (sid,rep),chunks in sorted(groups.items()):
    f=D/sid/rep
    if not (f/'done.json').exists():continue
    h=load(f/'hashes.json');qc=load(f/'quality.json')
    cells=[];points=[];steps=[];v=[]
    for chunk,(path,key) in sorted(chunks.items()):
        with zipfile.ZipFile(path) as z:
            blob=z.read(key)
        assert hashlib.sha256(blob).hexdigest()==h[chunk]
        with np.load(io.BytesIO(blob),allow_pickle=False) as a:
            sel=a['thermo'][:,0]
            v.extend(a['thermo'][sel>50000])
            take=sel[sel%100==0]>=50000
            cells.extend(a['cell'][take]);points.extend(a['frac'][take]);steps.extend(sel[(sel%100==0)&(sel>=50000)])
            if len(cells)==sum(take):Z=a['Z']
            assert np.array_equal(Z,a['Z'])
    assert np.array_equal(steps,np.arange(50000,80001,100))
    table=np.loadtxt(f/'thermo.csv',skiprows=1,delimiter=',')[-3000:]
    assert np.allclose(v,table,rtol=1.e-10,atol=1.e-9)
    seq,stats0=structure(np.array(points),np.array(cells),Z)
    history.extend(dict(id=sid,rep=rep,**r) for r in seq)
    # Release used 300 points (50.1...80 ps), a fixed average metric, and its own first frame.
    f300=np.array(points[1:])%1
    delta=np.diff(f300,axis=0)
    unwrap=np.concatenate([f300[:1],f300[:1]+np.cumsum(delta-np.rint(delta),axis=0)])
    dr=(unwrap[100:]-unwrap[:-100])@np.mean(cells[1:],axis=0)
    dr-=np.average(dr,axis=1,weights=atomic_masses[Z])[:,None,:]
    msd300=(dr**2).sum(2).mean()
    peak=max([order(f300[0],np.array(cells[1]),Z)['cluster']]+[r['cluster'] for r in seq[1:]])
    assert abs(msd300-qc['msd']['10ps']['all_A2'])<1e-6 and peak==qc['max_cluster'],(sid,rep,msd300,peak)
    out.append(dict(id=sid,rep=rep,msd300=msd300,peak300=peak,files=len(chunks),counts=str(counts(Z)),starts_at=steps[0],end=steps[-1],reported_cluster=qc['max_cluster'],reported_msd=qc['msd']['10ps']['all_A2'],**stats0))
assert len(out)==15
save('D_coordinates',out);save('D_structure',history)
