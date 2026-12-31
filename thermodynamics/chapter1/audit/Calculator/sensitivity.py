"""Sensitivity checks using project conventions rather than label matching."""
from compare import read,save,record,predict,D,COLUMNS,params
from formula import calc
from statistics import fmean
import csv
def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    # Full inventory is a screening exercise with the pre-existing project inputs.
    elems={r['element']:r for r in read('../Miedema/input/elements.csv')}
    def spec(label):
        r=elems[label]
        V,n,p,a,h,t=[float(r[k]) for k in ['V','n','phi','a','R','transition']]
        if label in ('Ca','Ba'):t,a=1,.04
        return (p,n,V,h,a),int(t)
    def model(pair,y):
        (a,ta),(b,tb)=map(spec,pair.split('-'))
        P=(10.7,12.35,14.2)[ta+tb]
        R=P*a[3]*b[3] if ta!=tb else 0
        return calc(a,b,1-y,P,9.4*P,R)
    with (D/'../Assignment/Miedema_157.csv').open(encoding='utf-8-sig',newline='') as f:
        master=list(csv.reader(f,delimiter=';'))[1:]
    screen=[]
    for r in master:
        pair=r[2]
        y,m,tol=[float(r[k].replace(',','.'))for k in (4,6,7)]
        f=model(pair,y)
        known=(pair,'Mied89')in params
        keys=['Chem','Alonso','Orig']
        if known:
            exact=predict(pair,'Mied89',y)
            assert max(abs(f[k]-exact[k])for k in keys)<1.e-9
        screen.append(dict(id=r[0],pair=pair,xB=y,M=m,tol=tol,
            parameters='pair_checked' if known else 'project_assumption',
            **{k:f[k]for k in keys},matches='|'.join(k for k in keys if abs(f[k]-m)<=tol+1.e-10)))
    assert len(screen)==157 and len(set(r['pair']for r in screen))==45
    save('screen157.csv',screen)
    print('Screen:',[(r['id'],r['pair'],r['matches'])for r in screen if r['matches']])
    # Reproduce the chart convention, varying volume correction and P separately.
    # Compare on exactly the same grid, never use observed experimental enthalpies for fitting.
    source={r['idx']:r for r in read('../BinarySources/archive_points.csv')}
    ss=[]
    grid=[]
    for r in master:
        if r[0]not in source:continue
        y,m,tol=[float(r[k].replace(',','.'))for k in (4,6,7)]
        pair=r[2]
        p=params[pair,'Mied89']
        A,B=[float(p['v'+k])**(2/3)for k in 'AB']
        h0=predict(pair,'Mied89',y)['Chem']
        h1=predict(pair,'Mied89',y)['Gamma']*y*(1-y)*A*B/((1-y)*A+y*B)
        h2=h1*(14.1/14.2 if p['P']=='14.2' else 1)
        q=source[r[0]]
        plot=float(q['H_plot'])
        assert abs(float(q['chart_formula'])-h2)<1.e-7,(r[0],q,h2)
        ss.append(dict(id=r[0],pair=pair,xB=y,plot=plot,M=m,Chem=h0,no_volume=h1,chart_parameters=h2))
        # Test a densely sampled interval within the last shown digit of xB.
        span=.5*10**(-len(r[4].split(',')[1]))
        points=[record(pair,y+span*j/100)for j in range(-100,101)]
        distance,k=min((min(abs(z[k]-m)for z in points),k)for k in COLUMNS)
        grid.append(dict(id=r[0],pair=pair,xB=y,halfwidth=span,M=m,tol=tol,
                    nearest_column=k,min_abs_diff=distance,beyond_tol=distance-tol))
    save('plot_decomposition.csv',ss)
    save('rounding_grid.csv',grid)
    print('Nearest after x rounding:',min((r['beyond_tol'],r['id'])for r in grid))
    stats=[]
    for group in ['all']+sorted(set(z['pair']for z in ss)):
        sub=[r for r in ss if group=='all'or r['pair']==group]
        stats.append(dict(pair=group,n=len(sub),**{'mae_'+k+'_vs_'+t:fmean(abs(r[k]-r[t])for r in sub)
               for t in ['plot','M']for k in ['Chem','no_volume','chart_parameters']}))
    print(stats[0])
    save('plot_mae.csv',stats)
if __name__=='__main__':main()
