"""Sensitivity to output windows, periodic diffusion and order diagnostics. Local inputs only."""
import argparse, json
from pathlib import Path

import numpy as np
from review import E, M, OUT, ROOT, TO_MOL, P0, PV, refs, alloys, read, save, digest

def structure(folder,done,counts,thermo_v):
    ffile=folder/'frames.npz'
    if not ffile.exists():return {}
    assert digest(ffile)==done['hashes']['frames.npz']
    with np.load(ffile) as ds:
        assert np.array_equal(ds['step'],np.arange(0,80001,100))
        f=ds['frac'][500:]
        cells=ds['cell'][500:]
        z=ds['Z']
    assert np.allclose(np.linalg.det(cells[1:]),thermo_v[9::10],rtol=1e-10)
    assert f.shape==(301,800,3)
    assert np.max(np.abs(np.diff(f,axis=0)))<.5
    masses=np.zeros(len(z))
    for n,count,mass in zip([29,28,40],counts,M):
        assert sum(z==n)==count
        masses[z==n]=mass
    # Co-moving Cartesian frame. Include both time origins and ends in the 30 ps interval.
    s=f-(f*masses[None,:,None]).sum(axis=1,keepdims=True)/masses.sum()
    coords=s@cells.mean(axis=0)
    out={}
    for lag in (10,50,100):
        jumps=coords[lag:]-coords[:-lag]
        mag2=(jumps*jumps).sum(axis=2)
        out['msd_'+str(lag//10)+'ps_A2']=mag2.mean()
        if lag==50:
            # split 30 ps into equal halves, then intersect origins and ends with each half
            out['msd5_first15']=mag2[:101].mean()
            out['msd5_last15']=mag2[150:].mean()
        if lag==100:
            for el,n in zip(E,[29,28,40]):
                if sum(z==n):out['msd10_'+el]=mag2[:,z==n].mean()
    if (folder/'phase.json').exists():
        info=json.loads((folder/'phase.json').read_bytes())['replicas'][0]
        assert info['full_history'] and info['sha256']==done['hashes']['frames.npz']
        window=info['windows']['production']
        for k in [1,5,10]:
            assert abs(window['msd'][str(k)+'ps']['all_A2']-out['msd_'+str(k)+'ps_A2'])<1e-9
        out.update(q6_max_fraction=window['max_coherent_fraction'],q6_max_cluster=window['max_cluster'])
        if window['mean_power']:
            key=max(window['mean_power'],key=window['mean_power'].get)
            out['max_axis']=key
            out['max_mean_power']=window['mean_power'][key]
    return out

def main(src):
    dst=OUT/src.name
    states=read(dst/'replicas.csv')
    results=ROOT/'completed'/'21570264'/'results'
    rows=[]
    blocks=[]
    measurements={}
    for s in states:
        sid=s['state']
        rep=int(s['rep'])
        path=Path(sid)/f'r{rep}'
        base=src/'results'/path
        done=json.loads((base/'done.json').read_bytes())
        meta=json.loads((base/'meta.json').read_bytes())
        n=np.array([meta['counts'][e] for e in E])
        entries=read(base/'thermo.csv')
        e,k,v,t=np.array([[float(r[u]) for u in ['Epot_eV','Ekin_eV','V_A3','T_K']] for r in entries[-6000:]]).T
        h=((e+k)*TO_MOL+v*PV*P0)/800
        assert abs(h[3000:].mean()-float(s['H_mean']))<1e-6
        rho=n@M*1.66053906660/v
        af=h[3000:]
        rec=dict(state=sid,rep=rep)
        groups=[(0,1500,'eq1'),(1500,3000,'eq2'),(3000,4500,'prod1'),(4500,6000,'prod2')]
        for name,values in [('H',h),('rho',rho),('T',t)]:
            for start,end,tag in groups:rec[name+'_'+tag]=values[start:end].mean()
            for leng in [150,300,500]:
                b=values[3000:].reshape(-1,leng).mean(axis=1)
                first,second=np.split(b,2)
                scale=np.sqrt((first.var(ddof=1)+second.var(ddof=1))/len(first))
                rec[name+'_z'+str(leng//10)]=(second.mean()-first.mean())/scale
        for j,(hb,rhob,tb) in enumerate(zip(h.reshape(-1,500),rho.reshape(-1,500),t.reshape(-1,500))):
            blocks.append(dict(state=sid,rep=rep,ps_lo=20+5*j,ps_hi=25+5*j,H=hb.mean(),rho=rhob.mean(),T=tb.mean()))
        rec.update(structure(results/path,done,n,v[-3000:]))
        rows.append(rec)
        measurements[sid,rep]=(n,af)
    save(dst/'window_check.csv',rows)
    save(dst/'blocks5ps.csv',blocks)
    summary=[]
    for s,row in zip(states,rows):
        assert row['state']==s['state'] and row['rep']==int(s['rep'])
        summary.append(dict(state=row['state'],rep=row['rep'],
            H_kJmol=float(s['H_mean']),H_SEM_3ps=float(s['H_sem30']),H_delta=float(s['H_half_delta']),
            rho_gcm3=float(s['rho_mean']),T_K=float(s['T_mean']),P_bar=float(s['P_mean']),
            MSD10_A2=row.get('msd_10ps_A2',''),cluster_max=row.get('q6_max_cluster',''),
            H_g_neff=s.get('H_qc_neff','')))
    save(dst/'summary.csv',summary)
    for r in rows:
        print(r['state'],r['rep'],*(round(r.get(k,float('nan')),3) for k in ['H_z15','H_z30','H_z50','msd_10ps_A2','msd5_first15','msd5_last15','q6_max_cluster','max_mean_power']))
    print('drift review',next(r for r in rows if r['state']=='657' and r['rep']==2))
    starts=sorted(set.intersection(*[{r['rep'] for r in rows if r['state']==sid} for sid in refs+alloys]))
    if not starts:return
    sens=[]
    for sid in alloys:
        n=measurements[sid,starts[0]][0]
        for group in [[s] for s in starts]+[starts]:
            def delta(st,end):
                def average(i):return np.mean([measurements[i,r][1][st:end].mean() for r in group])
                return average(sid)-n@np.array([average(u) for u in refs])/800
            item=dict(state=sid,starts=','.join(map(str,group)),first_15ps=delta(0,1500),last_15ps=delta(1500,3000),all_30ps=delta(0,3000))
            item['half_difference']=item['last_15ps']-item['first_15ps']
            sens.append(item)
    save(dst/'sensitivity.csv',sens)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('snapshot',type=Path)
    main(p.parse_args().snapshot)
