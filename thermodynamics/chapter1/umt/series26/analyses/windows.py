"""Offline checks of density and enthalpy windows. No estimate of an incomplete triplet."""
import csv, gzip, json, math
from pathlib import Path
from statistics import fmean, variance, stdev

BASE=Path(__file__).resolve().parents[1]
CHECK=BASE/'verified'
QC=BASE/'snapshots'/(BASE/'latest_snapshot.txt').read_text().strip()/'qc'
ELEMENTS=('Cu','Ni','Zr')
MASS=(63.546,58.6934,91.224)
WIDTHS=(83,100,150,166,250,300,375,500)

def read(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def save(name,data):
    with (CHECK/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        for r in data:w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})
def enthalpy(seq):
    assert [int(r['step'])for r in seq]==list(range(50010,80001,10))
    return [((float(s['Epot_eV'])+float(s['Ekin_eV']))*96.48533212331+
            1.01325*float(s['V_A3'])*6.02214076e-5)/800 for s in seq]
def drift(series,width):
    n=2*(len(series)//(2*width))
    assert n>=6
    start=(len(series)-width*n)//2
    m=[fmean(series[i:i+width]) for i in range(start,start+width*n,width)]
    a,b=m[:n//2],m[n//2:]
    delta=fmean(b)-fmean(a)
    se=math.sqrt((variance(a)+variance(b))/(n//2))
    assert se>0
    return delta,se,delta/se
def main():
    if not __debug__:raise RuntimeError('Run without -O')
    runs={(str(r['state_id']),str(r['replica'])):r for r in json.loads((QC/'qc.json').read_bytes())['replicas']
          if r['origin']=='extension' and r['status']=='complete'}
    cmp={r['id']:r for r in read(QC/'comparison29.csv')}
    refs=[]
    for el in ELEMENTS:
        r=read(BASE.parent/'final_review/production'/('REF-'+el+'-1566.csv.gz'))
        parts=[enthalpy([s for s in r if int(s['replica'])==k]) for k in range(1,4)]
        refs.append([fmean(vals)for vals in zip(*parts)])
    rec=[];grid=[]
    for r in read(CHECK/'replicas.csv'):
        i,k=r['id'],r['replica']
        meta=runs.pop((i,k))
        x=[float(cmp[i][e])for e in ELEMENTS]
        assert sum(round(t*800) for t in x)==800
        assert meta['thermo_sha256']==r['thermo_sha256']
        seq=read(CHECK/(i+'_r'+k+'_production.csv.gz'))
        h=enthalpy(seq)
        molar_mass=math.fsum(a*b for a,b in zip(MASS,x))
        rho=[molar_mass*800*1.66053906660/float(s['V_A3'])for s in seq]
        row=dict(id=i,replica=k,code=cmp[i]['code'],thermal_flags='|'.join(meta['flags']),phase_flags=r['warnings'])
        for values,field,label in [(rho,'density_g_cm3','rho'),(h,'h','H')]:
            q=meta[field]
            delta,se,z=drift(values,q['block_frames'])
            assert abs(delta-q['difference_halves'])<1.e-8 and abs(fmean(values)-q['mean'])<1.e-8
            assert (abs(z)>3)==(field+':drift' in meta['flags'])
            row.update({label+'_width_ps':q['block_frames']/100,label+'_delta':delta,label+'_SE':se,label+'_ratio':z})
        assert abs(fmean(h)-float(r['H_kJmol_atom']))<1.e-8
        for w in WIDTHS:
            d,sd,z=drift(rho,w)
            dh,sh,zh=drift(h,w)
            grid.append(dict(id=i,replica=k,block_ps=w/100,blocks=2*(1500//w),trim_each_end=1500-(1500//w)*w,
                             rho_delta=d,rho_SE=sd,rho_ratio=z,H_delta=dh,H_SE=sh,H_ratio=zh))
        for label in ('rho','H'):
            vals=[abs(g[label+'_ratio'])for g in grid[-len(WIDTHS):]]
            row.update({label+'_abs_min':min(vals),label+'_abs_max':max(vals),label+'_above3':sum(v>3 for v in vals)})
        for ps in (25,20,15,10):
            length=100*ps
            diff=fmean(h[-length:])-fmean(h)
            refdiff=math.fsum(u*(fmean(a[-length:])-fmean(a)) for u,a in zip(x,refs))
            row['shift_fixed_ref_'+str(ps)]=diff
            row['shift_all_'+str(ps)]=diff-refdiff
        assert abs(2*row['shift_fixed_ref_15']-float(r['H_last15_minus_first15']))<1.e-8
        rec.append(row)
        if row['thermal_flags'] or row['phase_flags']:
            print(i,k,row['thermal_flags'],row['phase_flags'],row['rho_above3'],row['shift_all_15'])
    assert not runs
    save('windows.csv',rec)
    save('block_checks.csv',grid)
    print(len(rec),'trajectories,',len(grid),'blocking tests')
if __name__=='__main__':main()
