"""Binary enthalpy of mixing. Audit the full composition interval, then separate parameter choices."""
import csv
import sys
from collections import defaultdict
from math import sqrt, isclose
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'Miedema'))
from liquid import binary, coefficients, read

def save(name, rows):
    with (ROOT/name).open('w', encoding='utf8', newline='') as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        out.writeheader()
        for row in rows:
            out.writerow({k: format(v, '.12g') if isinstance(v, float) else v for k,v in row.items()})

def half(value):
    return .5 * 10**(-len(value.partition('.')[2]))

def group(rows):
    result = defaultdict(list)
    for row in rows:
        result[row['pair']].append(row)
    return result

def curve(pair, x, factor=1., volume=False, p=14.1):
    a,b = pair.split('-')
    return binary(a,b,1-x,volume=volume,mode='chapter',round4=False,r_factor=factor,pTT=p)

def peak(pair):
    a,b = pair.split('-')
    S,T,_,_,g = coefficients(a,b,False,14.1,1.,'chapter')
    x = sqrt(S)/(sqrt(S)+sqrt(T))
    h = g*S*T/(sqrt(S)+sqrt(T))**2
    assert isclose(h, curve(pair,x), abs_tol=1.e-10)
    for k in range(101):
        assert min(0,h)-1.e-10 <= curve(pair,k/100) <= max(0,h)+1.e-10
    return x,h

def distance(m,dm,lo,hi):
    return max(0., lo-m-dm, m-dm-hi)

def residuals(data, formula, archive):
    rows = []
    trace = {r['idx']:r for r in read('../BinarySources/archive_points.csv')}
    for r in data:
        key, pair = r['id'], r['pair']
        a,b = pair.split('-')
        old = archive[key]
        x,m = float(r['xB']),float(old['m'])
        assert old['sys']==pair and m==float(r['M_archive']) and x==float(old['form'].split(b)[-1])
        dx,dm = half(old['form'].split(b)[-1]),half(old['m'])
        xp,hp = peak(pair)
        h = curve(pair,x)
        known = int(pair in formula)
        p_range_error = plot_error = ''
        if known:
            check = trace[key]
            assert abs(float(check['chart_formula'])-h) < 1.e-8
            plot_error = int(check['outside'])
            limits = formula[pair]
            bounds = [hp*float(limits[k])/float(limits['P_test']) for k in ('P_low_px2','P_high_px2')]
            p_range_error = distance(m,dm,min(0,*bounds),max(0,*bounds))
        else:
            assert key not in trace
        low,high = max(0,x-dx),min(1,x+dx)
        candidates = [curve(pair,t) for t in [low,high,max(low,min(xp,high))]]
        local = distance(m,dm,min(candidates),max(candidates))
        best = distance(m,dm,min(0,hp),max(0,hp))
        assert best <= local+1.e-10
        rows.append(dict(id=key,pair=pair,figure_checked=known,T=r['T'],xB=x,dx=dx,M=m,dM=dm,
                         fixed=h,xB_extreme=xp,H_extreme=hp,gap_at_rounded_x=local,
                         gap_any_x=best,gap_any_x_and_P_pixel=p_range_error,plot_incompatible=plot_error,
                         V2=r['V2'],archive_ref=old['ref']))
    return rows

def variants(r,formula):
    pair,x = r['pair'],float(r['xB'])
    a,b = pair.split('-')
    v = binary(a,b,1-x)
    assert abs(v-float(r['V2']))<1.e-8 and abs(binary(b,a,x)-v)<1.e-9
    h = curve(pair,x)
    scaled = curve(pair,x,.73)
    corrected = curve(pair,x,.73,True)
    return dict(id=r['id'],pair=pair,figure_checked=int(pair in formula),xB=x,T=r['T'],
                reference=float(r['reference']),M_archive=r['M_archive'],
                fixed=h,scaled_R=scaled,scaled_R_volume=corrected,V2=v,
                shift_R=scaled-h,shift_volume=corrected-scaled,shift_grid=v-corrected,
                RK=float(r['RK']),CALPHAD=float(r['CALPHAD']))

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    formula = {r['system']:r for r in read('../BinarySources/formula_check.csv')}
    for pair,row in formula.items():
        assert abs(curve(pair,.5)-float(row['H50']))<1.e-8
    archived = {r['idx']:r for r in read('input/archive584.csv') if 279<=int(r['idx'])<=435}
    diagnostic = residuals(read('../BinaryComparison/results/archive157.csv'),formula,archived)
    assert len(diagnostic)==len(archived)==157 and len(group(diagnostic))==45
    subset = [r for r in diagnostic if r['figure_checked']]
    assert len(subset)==46 and sum(r['plot_incompatible'] for r in subset)==44
    summary = []
    for pair,rows in sorted(group(diagnostic).items()):
        first = rows[0]
        checked = first['figure_checked']
        summary.append(dict(pair=pair,figure_checked=checked,n=len(rows),xB_extreme=first['xB_extreme'],
               H_extreme=first['H_extreme'],H50_fixed=curve(pair,.5),H50_R073=curve(pair,.5,.73),
               H50_V2=binary(*pair.split('-'),.5),n_out_at_rounded_x=sum(r['gap_at_rounded_x']>1.e-9 for r in rows),
               n_out_any_x=sum(r['gap_any_x']>1.e-9 for r in rows),
               n_out_any_x_and_P_pixel=sum(r['gap_any_x_and_P_pixel']>1.e-9 for r in rows) if checked else '',
               n_out_plot=sum(r['plot_incompatible'] for r in rows) if checked else ''))
    states = [variants(r,formula) for r in read('../BinaryComparison/results/revised94.csv')]
    systems = group(states)
    assert len(states)==94 and len(systems)==5
    scores = []
    for key in ('fixed','scaled_R','scaled_R_volume','V2','RK','CALPHAD'):
        def error(rows): return fmean(abs(r[key]-r['reference']) for r in rows)
        scores.append(dict(model=key,MAE_rows=error(states),MAE_systems=fmean(map(error,systems.values())),
                           **{p:error(g) for p,g in sorted(systems.items())}))
    save('ranges157.csv',diagnostic)
    save('pairs45.csv',summary)
    save('variants94.csv',states)
    save('scores.csv',scores)
    for rows in (subset,diagnostic):
        print(len(rows),[(k,sum(r[k]>1.e-9 for r in rows if r[k]!='')) for k in ('gap_at_rounded_x','gap_any_x','gap_any_x_and_P_pixel')])
    print('Indices outside the five inferred curves at every composition and every pixel-compatible scale')
    print([r['id'] for r in subset if r['gap_any_x_and_P_pixel']>1.e-9])
if __name__=='__main__': main()
