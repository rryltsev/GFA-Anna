"""Recompute tables from the saved predictions, without ML software."""
from pathlib import Path
import numpy as np, pandas as pd, hashlib,json
out=Path('results')
models=['dpa','mat-flash','mat-flash-omat','mat-pro','mat-pro-omat']
def score():
    records=[]; perframe=[]; modes=[]; checks=[]
    for ref in ['nomad/cu46zr46al8','binary','ternary','nomad/cu46zr46al8_all']:
        path=Path('reference')/(ref+'.npz')
        j=dict(np.load(path))
        for m in models:
            p=out/(m+'-'+path.name)
            if ref.endswith('all') and m not in ('dpa','mat-pro-omat'):continue
            b=dict(np.load(p))
            assert b['refhash']==hashlib.sha256(path.read_bytes()).hexdigest()
            assert np.array_equal(b['id'],j['id'])
            z=j['z']
            f=j['forces'];err=b['forces']-f
            dp=-b['stress'][:,:3].mean(1)*160.2176634-j['pressure'] if 'pressure' in j else None
            groups={'all':np.ones(len(f),dtype=bool)}
            if 'parent' in j:
                groups.update({'parent'+str(i):j['parent']==i for i in range(4)})
                for t in [1300,1600]:groups[str(t)+'_100K']=abs(j['temperature']-t)<=100
            else:groups.update({g:j['group']==g for g in np.unique(j['group'])})
            if ref=='binary':
                keep=np.ones(len(f),bool)
                for i in range(len(f)):
                    for k in np.flatnonzero(keep[:i]):
                        if np.array_equal(z[i],z[k]) and np.max(abs(j['cell'][i]-j['cell'][k]))<1.e-4 and np.max(abs(j['xyz'][i]-j['xyz'][k]))<1.e-4:
                            keep[i]=False
                            break
                groups.update({'unique_'+g:sel&keep for g,sel in groups.items()})
            for key,sel in groups.items():
                if not sel.any():continue
                zz=np.broadcast_to(z,f.shape[:2])[sel]
                for elem in [0]+sorted(np.unique(zz).tolist()):
                    mask=zz==elem if elem else np.ones(zz.shape,bool)
                    de=err[sel][mask]
                    r=dict(reference=ref,model=m,subset=key,Z=elem,nframes=sel.sum(),natoms=mask.sum(),mae=np.mean(abs(de)),rmse=np.sqrt(np.mean(de**2)),q95=np.quantile(abs(de),.95),f_rms=np.mean(f[sel][mask]**2)**.5)
                    if not elem and dp is not None:
                        r.update(dp_GPa=dp[sel].mean(),p_mae_GPa=abs(dp[sel]).mean(),p_rmse_GPa=np.mean(dp[sel]**2)**.5)
                    records.append(r)
            for i,fid in enumerate(j['id']):
                r=dict(reference=ref,model=m,id=fid,mae=np.mean(abs(err[i])),rmse=np.mean(err[i]**2)**.5,atoms=len(f[i]),v_A3=np.linalg.det(j['cell'][i])/len(f[i]))
                for k in ('temperature','parent','step','group'):
                    if k in j:r[k]=j[k][i]
                if dp is not None:r.update(p_ref=j['pressure'][i],dp=dp[i])
                if len(b['mirror']):
                    r.update(inversion_max=np.max(abs(b['mirror'][i]+b['forces'][i])),inversion_rms=np.mean((b['mirror'][i]+b['forces'][i])**2)**.5)
                perframe.append(r)
    for rule in ['pair8','pair12','nearest12']:
        a=pd.read_csv(out/f'mode_{rule}.csv')
        for mode,mat in a.groupby('mode'):
            for label,x in [('all',mat)]+[('Z'+str(k),v) for k,v in mat.groupby('Z')]+[('parent'+str(k),v) for k,v in mat.groupby('parent')]:
                for m in models:
                    delta=x[m]-x.DFT
                    strong=x.DFT.abs()>=.1
                    modes.append(dict(model=m,rule=rule,mode=mode,subset=label,projections=len(x),mae=abs(delta).mean(),rmse=np.mean(delta**2)**.5,above_0p1=strong.sum(),opposite_sign=int(((x[m]*x.DFT<0)&strong).sum())))
    for m in models:
        j=json.loads((out/(m+'_tech.json')).read_text())
        for x in ['Ni','Cu']:
            v=j[x]
            checks.append(dict(model=m,probe=x,max_fd_err=max(abs(a-b) for i,a,b in v['fd']),max_trace_err_GPa=abs(np.diff(v['trace_over3'])[0])*160.2176634,
                signs_ok=all(a*b>0 for i,a,b in v['fd']),**{op+'_maxF':xy[1] for op,xy in v['ef'].items()},
                rate100=j[x+'100']['rate'],rate1000=j[x+'1000']['rate'],bytes1000=j[x+'1000']['bytes']))
    for file,rows in [('scores',records),('frame_errors',perframe),('modes',modes),('technical',checks)]:
        pd.DataFrame(rows).to_csv(out/(file+'.csv'),index=False,float_format='%.10g')
    print(pd.DataFrame(records).query("Z==0 and subset=='all'")[['model','reference','mae','rmse','p_mae_GPa']].round(5))
if __name__=='__main__':score()
