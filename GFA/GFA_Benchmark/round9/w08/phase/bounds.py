"""Tabulated ORCHID boundary lines for binary model checks only. No remote calls."""
from pathlib import Path
import csv,json,hashlib

d=Path(__file__).resolve().parent
downloads={r['path']:r for r in map(json.loads,(d/'download.jsonl').read_text(encoding='utf8').splitlines()) if r.get('sha256')}
def read(name):
    raw=(d/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==downloads[name]['sha256']
    return json.loads(raw)
def write(name,cols,data):
    with (d/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(cols.split())
        w.writerows(data)
# Interpolate boundary positions, never cross an invariant or a track break.
rows=[];solids=[];scenarios=[]
ids=['AlLa-00Yin','AlLa-01Cac','AlLa-06Zho','AlLa-18Lia','LaC-11Pen']
for stem in ids:
    name=stem+'.json'
    m=read(name)
    url=downloads[name]['url']
    assert m['status']=='ok' and m['engine']=='pycalphad 0.11.2'
    assert m['x_component']==('C' if stem.startswith('LaC') else 'LA')
    for temperature in [773,845.15]:
        phases={}
        for i,region in enumerate(m['regions']):
            for j,r in enumerate(region):
                assert len(r['T'])==len(r['x'])
                for a,b in zip(list(zip(r['T'],r['x'])),list(zip(r['T'],r['x']))[1:]):
                    (low,xlow),(high,xhigh)=sorted([a,b])
                    if not low<=temperature<high: continue
                    assert high-low<=25
                    x=xlow+(xhigh-xlow)*(temperature-low)/(high-low)
                    rows.append([name,m['original_source']['doi'],m['x_component'],temperature,i,j,r['phase'],low,xlow,high,xhigh,round(100*x,6),url])
                    phases.setdefault(r['phase'],[]).append(x)
        for phase,value in phases.items():
            solids.append([name,temperature,m['x_component'],phase,'|'.join(str(v) for v in sorted(set(round(100*z,3) for z in value)))])
        if stem.startswith('AlLa'):
            if temperature==845.15:
                assert not any(.505<z<.990 for k,v in phases.items() if k not in ('LIQUID','FCC_A1','DHCP') for z in v)
            assert not any(.505<z<.735 for k,v in phases.items() if k not in ('LIQUID','FCC_A1','DHCP') for z in v)
            target='AL2LA_C15'
            low,high=min(phases[target]),max(phases[target])
            y=1/3
        else:
            assert all(abs(v-2/3)<.000005 for v in phases['LAC2_C11A'])
            target='LA2C3_D5C'
            low,high=min(phases[target]),max(phases[target])
            y=.6
        for tag,z in [('lo',low),('hi',high)]:
            if abs(z-y)<=.00001:continue  # resolution of x arrays
            x=round(z*100,3)
            st='%.3f'%x
            other='%.3f'%(100-x)
            tc='773' if temperature==773 else '845_15'
            edge,f,original=('C-La','La'+other+'C'+st,'La2C3') if m['x_component']=='C' else ('Al-La','Al'+other+'La'+st,'Al2La')
            scenarios.append([stem+'_'+tc+'_'+tag,'Al-C-La',edge,f,original,'calculated_interpolation','ORCHID v2026.10, '+target+', '+m['original_source']['doi'],url,f'Линейная интерполяция по ветви бинарной расчётной диаграммы, {temperature} K. Округление 0.001 ат.%. Не эксперимент.'])
write('calculated.csv','scenario system edge formula replace_formula kind source url note',scenarios)
write('segments.csv','file doi variable T_K region_index phase_index phase T_lo x_lo T_hi x_hi x_atpct url',rows)
write('model_edges.csv','file T_K variable phase endpoints_atpct',solids)
print(len(rows),'segments,',len(scenarios),'calculated scenarios')
