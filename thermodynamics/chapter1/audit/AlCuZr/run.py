"""Reproduce the 25-point check, published reactions and equilibrium assemblages."""
from assembly import solve, save
from ac_model import (ROOT, R, PHASES, solutions, chemical, ex, Hmix, load, sweep,
                      intermetallics, line_min, bound_solution, np)
import json
from collections import Counter

# Second transcription of the two relevant first series only. Quantities
# in mmol, integral heat in kJ/mol atom. Witusiewicz et al. 1998 pp. 707-708.
W = {3:([51.55,42.19,0.],
        'Cu Al Zr Zr Cu Al Zr Zr Cu Al Zr Zr Cu Al Zr Zr Cu Al Zr Cu Al'.split(),
        [1.6538,2.0644,.9713,1.5665,1.5468,1.8939,2.2111,2.0029,1.6806,2.0199,2.1245,
         2.8492,1.6286,2.0310,3.0147,2.9445,1.7278,2.1682,2.8590,1.5736,1.8754],
        [-15.8,-16.0,-16.6,-18.4,-18.6,-18.0,-21.3,-25.4,-24.4,-25.0,-28.1,-32.1,
         -32.6,-31.5,-35.5,-36.5,-36.7,-37.0,-39.0,-38.2,-38.0]),
     5:([0.,32.10,37.90],'Cu Zr Al Al Al Cu Zr Al'.split(),
        [1.676,1.910,1.627,2.283,2.546,1.646,1.893,3.228],
        [-15.4,-15.4,-17.8,-20.1,-22.1,-22.0,-21.8,-24.5])}

def crosscheck(steps,before):
    ids=[]
    result=[]
    for tab,(start,metals,additions,H) in W.items():
        n=np.array(start)
        for j,(m,b,h) in enumerate(zip(metals,additions,H,strict=True),1):
            n[['Al','Cu','Zr'].index(m)]+=b
            x=n/n.sum()
            code=f'AC-{tab}.1.{j:02d}'
            if j<=2:
                continue
            ids.append(code)
            target=steps[code]
            dx=max(abs(x-np.array([float(target['x_'+a]) for a in ('Al','Cu','Zr')])))
            assert dx<1.e-10 and abs(h-float(target['H_kJ_mol']))<1.e-9, (code,dx,h)
            result.append(dict(code=code,table=tab,step=j,added=m,mmol=b,Al=x[0],Cu=x[1],Zr=x[2],
                               H_exp_kJ_mol_atom=h,max_abs_dx=dx))
    assert set(ids)=={code for code,r in before.items() if r['status']=='unresolved'}
    save('primary_check25.csv',result)
    return max(v['max_abs_dx'] for v in result)
# Liquid compositions at invariant events from Table 3, p. 50, selected
# to check the competing phases close to the 1485 K measurement.
INVAR = [
 ("C1",1756,.5065,.0050,.4885,"Al4Zr5 Al3Zr2"),
 ("C2",1534,.3255,.1896,.4850,"Al4Zr5 AlZr"),
 ("C3",1531,.3037,.1873,.5090,"Al4Zr5 tau3"),
 ("C4",1529,.3097,.1893,.5010,"AlZr tau3"),
 ("C5",1523,.2685,.4593,.2721,"tau4 Al2Zr"),
 ("C6",1508,.3063,.2494,.4443,"tau3 Al2Zr"),
 ("C7",1499,.0970,.1867,.7162,"tau2 bcc"),
 ("C8",1498,.3972,.4270,.1458,"tau6 Al2Zr"),
 ("C9",1496,.1674,.2653,.5673,"tau3 tau2"),
 ("C10",1488,.4024,.5139,.0837,"tau6 tau7"),
 ("C11",1484,.1415,.6442,.2143,"tau4 Cu51Zr14"),
 ("C12",1477,.1752,.6923,.1326,"tau11 tau4"),
 ("C13",1471,.1117,.7281,.1601,"Cu51Zr14 tau11"),
 ("U1",1666,.4908,.0671,.4422,"Al3Zr2 Al2Zr Al4Zr5"),
 ("U2",1644,.3211,.0062,.6727,"Al2Zr3 Al3Zr5 Al4Zr5"),
 ("U3",1570,.2893,.0206,.6901,"Al3Zr5 bcc Al4Zr5"),
 ("E1",1529,.3097,.1893,.5010,"Al4Zr5 AlZr tau3"),
 ("U4",1528,.3613,.1836,.4551,"Al4Zr5 AlZr Al2Zr"),
 ("E2",1505,.3284,.2127,.4589,"AlZr Al2Zr tau3"),
 ("U5",1471,.3173,.5230,.1597,"Al2Zr tau4 tau6"),
 ("E3",1466,.1408,.6961,.1630,"Cu51Zr14 tau4 tau11"),
 ("U6",1429,.4809,.3817,.1374,"Al2Zr tau7 tau6"),
 ("U7",1426,.4867,.3771,.1363,"Al2Zr tau7 M3Zr"),
 ("U8",1369,.2359,.1049,.6591,"bcc Al4Zr5 AlZr2"),
 ("U9",1364,.0468,.8501,.1031,"Cu51Zr14 tau11 tau1"),
]


def check_invariants():
    samples=[]
    for label,t,a,c,z,ph in INVAR:
        if label=='C8':
            samples.append(dict(event=label,variant='as_printed',T=t,Al=a,Cu=c,Zr=z,
                                sum_x=a+c+z,phase=ph,TPD_Jmol='',note='sum_x=0.9700'))
            todo=[('renorm',a,c,z),('Al_plus_003',a+.03,c,z),('Cu_plus_003',a,c+.03,z),
                  ('Zr_plus_003',a,c,z+.03)]
        else:
            todo=[('standard',a,c,z)]
        for variant,aa,cc,zz in todo:
            x=np.array([[aa,cc,zz]])/(aa+cc+zz)
            fs=intermetallics(t)
            for mode in ('ac','literal_sum'):
                mu=chemical(x,t,mode)
                for n in ph.split():
                    if n in fs:
                        v=line_min(fs[n],mu)[0][0]
                    else:
                        v=bound_solution(t,n,mu)[0][0]
                    samples.append(dict(event=label,variant=variant,T=t,Al=aa,Cu=cc,Zr=zz,
                                        sum_x=aa+cc+zz,phase=n,liquid=mode,TPD_Jmol=v,
                                        note='normalized before mu'))
    save('table3_check.csv',samples)
    return {mode:{nm:float(max(abs(d['TPD_Jmol']) for d in samples if d['variant']=='standard'
                                  and d['event']==nm and d['liquid']==mode))
                  for nm,_,_,_,_,_ in INVAR if nm!='C8'} for mode in ['ac','literal_sum']}


# Last two independent runs of Table 5, p.708. Keep all rows, including
# binary and discrepant x_Al, separate from the prior 87 records.
OTHER = {3:([0.,20.24,40.46],
    'Cu Zr Al Al Al Cu Zr Al Al Al Cu Zr Al Al Al Cu Zr'.split(),
    [1.221,2.414,1.709,1.731,2.320,1.341,2.823,2.387,2.524,2.598,
     1.166,2.366,2.813,2.872,3.154,1.163,2.370],
    [0,0,.026,.051,.082,.081,.078,.106,.135,.162,.159,.156,.183,.208,.235,.232,.226],
    [-12.9,-12.9,-15.7,-18.1,-20.8,-20.7,-20.4,-23.3,-25.9,-29.4,
     -29.1,-28.6,-31.4,-34.4,-35.9,-35.9,-35.5]),
    4:([12.42,18.87,37.85],
    'Cu Zr Al Al Cu Zr Cu Zr Cu Zr Al Al Cu Zr'.split(),
    [1.105,2.288,2.157,2.576,1.408,2.859,1.102,2.250,1.363,2.763,2.250,2.776,1.020,2.080],
    [.176,.171,.195,.222,.218,.210,.207,.202,.198,.192,.212,.235,.233,.228],
    [-31.2,-31.2,-33.1,-34.8,-33.6,-32.9,-33.6,-33.1,-33.1,-33.2,-33.2,-34.6,-35.3,-35.8])}

def extra():
    rows=[]
    for run,(start,metals,addition,a,H) in OTHER.items():
        n=np.array(start)
        uncertainty=(n>0)*.005
        for j,(m,b,xp,h) in enumerate(zip(metals,addition,a,H,strict=True),1):
            n[['Al','Cu','Zr'].index(m)]+=b
            uncertainty[['Al','Cu','Zr'].index(m)]+=.0005
            x=n/n.sum()
            low=(n[0]-uncertainty[0])/(n.sum()+uncertainty.sum()-2*uncertainty[0])
            high=(n[0]+uncertainty[0])/(n.sum()-uncertainty.sum()+2*uncertainty[0])
            rows.append(dict(code=f'AC-5.{run}.{j:02d}',added=m,mmol=b,Al=x[0],Cu=x[1],Zr=x[2],
                      printed_Al=xp,x_Al_lo=low,x_Al_hi=high,dx_atpct=100.*(x[0]-xp),H_exp_kJmol=h,
                      note='binary' if x[0]==0 else ('recheck' if low>xp+.0005 or high<xp-.0005 else 'separate')))
    return rows


def evaluate(x):
    t=1485
    x=x/x.sum(axis=1,keepdims=True)
    q,pts,c92=sweep(x,t)
    mus,w,coords,errors=solve(x,t)
    check={n:line_min(v,mus)[0] for n,v in intermetallics(t).items()}
    for n in PHASES:
        check[n]=bound_solution(t,n,mus)[0]
    floor=np.min(list(check.values()),axis=0)
    assert np.min(floor)>-1.e-6 and np.max(floor)<2.e-5
    drop=np.sum((chemical(x,t)-mus)*x,axis=1)
    h=Hmix(x,t)
    stats=[]
    details=[]
    for i,b in enumerate(w):
        lowest,n=min((v[i],n) for n,v in q.items() if n!='L')
        assert (lowest>2e-5)==(list(b)==['L'])
        assert drop[i]>=-1.e-6 and abs(q['L'][i])<=2.e-5
        assert min(min(c) for c in coords[i].values())>=0.
        err=max(abs(sum(f*coords[i][k] for k,f in b.items())-x[i]))
        assert err<1.e-9 and abs(sum(b.values())-1.)<1.e-9
        f=b.get('L',0.)
        stats.append(dict(Al=x[i,0],Cu=x[i,1],Zr=x[i,2],H_L_kJmol=h[i],
                        nearest_solid=n,D_solid_Jmol=lowest,D_L_Jmol=q['L'][i],
                        test_Al=pts[n][i,0],test_Cu=pts[n][i,1],test_Zr=pts[n][i,2],
                        predicted=('L_only' if f==1. else ('mixed' if f>0 else 'no_L')),
                        phases='+'.join(sorted(b)),L_fraction=f,G_drop_Jmol=drop[i],
                        mu_Al=mus[i,0],mu_Cu=mus[i,1],mu_Zr=mus[i,2],min_dual_Jmol=floor[i],
                        mass_error=err,root_resid=errors[i],auto_submit='no'))
        details.append([dict(phase=k,fraction=b[k],Al=coords[i][k][0],Cu=coords[i][k][1],
                             Zr=coords[i][k][2]) for k in sorted(b)])
    return stats,details,q,check,c92


def sensitivity(x,ids):
    trials=[]
    for t,mode in [(1450,'ac'),(1470,'ac'),(1485,'ac'),(1490,'ac'),(1485,'literal_sum')]:
        q,_,_=sweep(x,t,mode,tol=2.e-4)
        for i,code in enumerate(ids):
            low,n=min((v[i],n) for n,v in q.items() if n!='L')
            trials.append(dict(code=code,T=t,mode=mode,nearest_solid=n,D_solid_Jmol=low,
                     D_L_Jmol=q['L'][i],passes_tangent_test=int(low>2.e-4 and q['L'][i]>=-2.e-4)))
    save('temperature.csv',trials)
    return {(r['code'],r['T'],r['mode']):r for r in trials}


def fixed_G(t,x,phases):
    """G(assemblage) minus pure LIQUID reference, J/mol atom.
    Envelope derivative obtained by keeping amounts and compositions fixed.
    """
    comp=intermetallics(t)
    u,k,d=solutions(t)
    out=[]
    for bulk,parts in zip(x,phases,strict=True):
        energy=-bulk@u
        for b in parts:
            z=np.array([b[s] for s in ('Al','Cu','Zr')])
            if b['phase']=='L':
                g=z@u+ex(z,k,d)+R*t*(z@np.log(z))
            else:
                r,s,p,coef=comp[b['phase']]
                if coef:
                    y=((z-s)@(r-s))/((r-s)@(r-s))
                    assert 0.<y<1.
                    g=p(y)+coef*(y*np.log(y)+(1-y)*np.log(1-y))
                else:g=p(0)
            energy+=b['fraction']*g
        out.append(energy)
    return np.array(out)


def enthalpy(cases,details):
    t=1485.
    xx=np.array([[b[s] for s in ('Al','Cu','Zr')] for b in cases])
    g=fixed_G(t,xx,details)
    def at(h):
        gt=(fixed_G(t+h,xx,details)-fixed_G(t-h,xx,details))/(2*h)
        return (g-t*gt)/1000.
    H=at(.05)
    assert max(abs(H-at(.1)))<1.e-6
    gu=solutions(t)[0]
    gL=((chemical(xx,t)-gu)*xx).sum(1)
    assert np.max(abs(gL-g-[c['G_drop_Jmol'] for c in cases]))<1.e-6
    out=[]
    for i,c in enumerate(cases):
        if c['predicted']=='L_only':
            assert abs(H[i]-c['H_L_kJmol'])<1.e-6
        if c['geometry']=='cell800':continue
        measured=c['H_exp_nominal_kJmol']
        out.append(dict(code=c['code'],geometry=c['geometry'],T=t,state=c['predicted'],
                        H_exp=measured,H_liquid=c['H_L_kJmol'],H_assembly=H[i],
                        err_L=c['H_L_kJmol']-measured,err_assembly=H[i]-measured))
    save('enthalpy_kJmol.csv',out)
    stats=[]
    for geom in ('nominal','extra'):
        for state in ('L_only','mixed','no_L','all'):
            g=[r for r in out if r['geometry']==geom and state in (r['state'],'all')]
            stats.append(dict(geometry=geom,state=state,n=len(g),**{
                mode+'_'+m:f([r[mode] for r in g]) for mode in ('err_L','err_assembly')
                for m,f in [('bias',np.mean),('mae',lambda v:np.mean(np.abs(v)))]}))
    save('enthalpy_stats_kJmol.csv',stats)


def main():
    (ROOT/'results').mkdir(exist_ok=True)
    s,p,x,y=load()
    dx=crosscheck(s,p)
    reactions=check_invariants()
    extra_rows=extra()
    ex3=[r for r in extra_rows if r['Al']>0]
    xe=np.array([[r[k] for k in ('Al','Cu','Zr')] for r in ex3])
    ids=list(s)
    eids=[r['code'] for r in ex3]
    n=len(s)
    cases=[dict(code=c,geometry=g,T_K=1485,cell=s[c]['sample_key'],prior=p[c]['status'],
                H_exp_nominal_kJmol=float(s[c]['H_kJ_mol']),near_thirds=int(p[c]['near_thirds']))
           for g in ('nominal','cell800') for c in ids]
    cases.extend(dict(code=r['code'],geometry='extra',T_K=1485,cell='',prior=r['note'],
                      H_exp_nominal_kJmol=r['H_exp_kJmol'],near_thirds='') for r in ex3)
    print('Computing global bounds and equilibria',len(cases),flush=True)
    rows,details,q,check,c92=evaluate(np.vstack((x,y,xe)))
    for c,d in zip(cases,rows,strict=True):c.update(d)
    def ident(i):
        return {k:cases[i][k] for k in ('code','geometry','T_K')}
    save('equilibrium.csv',cases)
    enthalpy(cases,details)
    save('phase_details.csv',[{**ident(i),**b} for i,dd in enumerate(details) for b in dd])
    save('tangent.csv',[{**ident(i),**{n:q[n][i] for n in q},'Cu9Zr2_printed':c92[i]}
                        for i in range(len(rows))])
    save('dual.csv',[{**ident(i),**{n:check[n][i] for n in check}} for i in range(len(rows))])
    save('table5_new.csv',extra_rows)
    print('Temperature checks',flush=True)
    trials=sensitivity(x,ids)
    open25=[]
    for i,code in enumerate(ids):
        a,b=rows[i],rows[i+n]
        assert a['phases']==b['phases']
        assert (a['predicted']=='L_only')==(p[code]['status']=='unresolved')
        if p[code]['status']!='unresolved':continue
        open25.append(dict(code=code,cell=s[code]['sample_key'],H_exp_kJmol=float(s[code]['H_kJ_mol']),
                       H_L_kJmol=a['H_L_kJmol'],prior_phase=p[code]['test_phase'],
                       prior_D_Jmol=float(p[code]['TPD_Jmol']),nearest_solid=a['nearest_solid'],
                       D_1485=a['D_solid_Jmol'],cell_D_1485=b['D_solid_Jmol'],
                       D_1450=trials[code,1450,'ac']['D_solid_Jmol'],
                       D_1470=trials[code,1470,'ac']['D_solid_Jmol'],
                       D_1490=trials[code,1490,'ac']['D_solid_Jmol'],
                       predicted=a['predicted'],auto_submit='no'))
    assert len(open25)==25
    save('unresolved25.csv',open25)
    def summarize(rr):
        return dict(n=len(rr),assemblages=Counter(r['phases'] for r in rr),
                    classifications=Counter(r['predicted'] for r in rr),
                    max_balance=max(r['mass_error'] for r in rr),
                    min_dual_Jmol=min(r['min_dual_Jmol'] for r in rr),
                    max_dual_Jmol=max(r['min_dual_Jmol'] for r in rr),
                    max_root_resid=max(r['root_resid'] for r in rr))
    out=dict(primary_max_dx=dx,table3_max_abs_contact_residuals_Jmol=reactions,
             phases=list(q),nominal=summarize(cases[:n]),cell800=summarize(cases[n:2*n]),
             extra=summarize(cases[2*n:]),
             near_thirds=summarize([c for c in cases[:n] if c['near_thirds']]),
             temperature_L_count={str(t):sum(trials[c,t,'ac']['passes_tangent_test'] for c in ids)
                                  for t in (1450,1470,1485,1490)},
             literal_sum_count=sum(trials[c,1485,'literal_sum']['passes_tangent_test'] for c in ids),
             former25=dict(unique_cells=len({c['cell'] for c in open25}),
                        nearest_solid=Counter(c['nearest_solid'] for c in open25),
                        TPD_min_Jmol=min(c['D_1485'] for c in open25),
                        TPD_max_Jmol=max(c['D_1485'] for c in open25)))
    (ROOT/'results'/'summary.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
