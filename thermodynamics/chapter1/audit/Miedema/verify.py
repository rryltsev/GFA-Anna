"""Run in Python >=3.10, without -O. No training. Output in results/."""
from liquid import ROOT, read, binary, miedema, combinations
import csv, re, itertools, math, statistics as st
from collections import defaultdict

out=ROOT/'results'
def save(name,rows):
    out.mkdir(exist_ok=True)
    with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in r.items()})

def metric(values):
    return dict(n=len(values),MAE=st.mean(map(abs,values)),bias=st.mean(values),
                RMSE=math.sqrt(st.mean(x*x for x in values)),max_abs=max(map(abs,values)))

def grid():
    pairs=defaultdict(dict)
    for name,n in [('md45',45),('md6',6),('md_other',13)]:
        rows=read('input/'+name+'.csv')
        assert len(rows)==101*n
        for r in rows:
            s=r['pair']
            k=round(100*float(r['xB']))
            value=float(r['MD'])
            assert k not in pairs[s] or value==pairs[s][k]
            pairs[s][k]=value
    assert len(pairs)==61 and all(set(q)==set(range(101)) for q in pairs.values())
    checks=[]
    for s,t in sorted(pairs.items()):
        i,j=s.split('-')
        for label,kw in [('grid',{}),('full_precision',dict(round4=False)),('P_TT_14.2',dict(pTT=14.2)),
                         ('S4_plus_raw_R',dict(pTT=14.2,mode='print')),('no_area_correction',dict(volume=False))]:
            err=[]
            for k,h in t.items():
                x=1-k/100
                y=binary(i,j,x,**kw)
                assert abs(y-binary(j,i,1-x,**kw))<1e-9
                if k in (0,100):assert y==0
                err.append(y-h)
            z=metric(err)
            if label=='grid':assert z['max_abs']<=0.00050001,(s,z)
            checks.append(dict(pair=s,variant=label,within_0p0005=sum(abs(e)<=0.00050001 for e in err),**z))
    save('grid',checks)
    return pairs

def archive(pairs):
    b=[];t=[]
    raw=read('input/archive584.csv')
    assert [int(r['idx']) for r in raw]==list(range(279,863))
    for r in raw:
        x={k:float(v) for k,v in re.findall('([A-Z][a-z]?)([.0-9]+)',r['form'])}
        z=sum(x.values())
        assert abs(z-1)<.00101 and set(x)==set(r['sys'].split('-'))
        x={k:v/z for k,v in x.items()}
        M=float(r['m'])
        h=miedema(x)
        row=dict(idx=r['idx'],system=r['sys'],form=r['form'],sum_raw=z,T_K=r['temp'],H_exp_archive=float(r['exp']),
                 M_archive=M,M_liq=h,delta=M-h,H_GRACE_archive=float(r['g']))
        if len(x)==2:
            i,j=sorted(x)
            s=i+'-'+j
            n=100*x[j]
            exact=abs(n-round(n))<1e-7
            q=pairs[s][round(n)] if exact else None
            variants={'P14p2':dict(pTT=14.2),'no_correction':dict(volume=False),'R_no_reduction':dict(r_factor=1),
                      'chapter_scenario':dict(mode='chapter',pTT=14.2,r_factor=1,round4=False),
                      'order5':dict(order=5),'order8':dict(order=8),'S4_plus_raw_R':dict(mode='print',pTT=14.2)}
            row.update(xB=x[j],on_grid=int(exact),M_V2=q,archive_minus_V2=(M-q if exact else None),
                       **{k:miedema(x,**kw) for k,kw in variants.items()})
            b.append(row)
        else:
            row['unverified_pairs']='|'.join(a+'-'+b0 for a,b0 in combinations(sorted(x),2) if a+'-'+b0 not in pairs)
            schemes=['Muggianu','Kohler']+['Toop_'+k for k in sorted(x)]
            for k in schemes:
                row[k]=miedema(x,k)
                assert abs(miedema(dict(reversed(list(x.items()))),k)-row[k])<1e-9
            row.update(M_min=min(row[k] for k in schemes),M_max=max(row[k] for k in schemes))
            row['outside_0p005']=int(M>row['M_max']+.005 or M<row['M_min']-.005)
            t.append(row)
    assert len(b)==157 and len(t)==427
    save('binary157',b)
    save('ternary427',t)
    selected=[r for r in b if r['on_grid']]
    assert len(selected)==83
    checks=[]
    for group,arr in [('binary',b),('on_grid',selected),('ternary',t)]:
        for sys in ['all']+sorted({v['system'] for v in arr}):
            sub=[r for r in arr if sys=='all' or sys==r['system']]
            names=['M_liq','H_GRACE_archive','M_archive']
            if group=='on_grid':names+=['M_V2']
            if group!='ternary':names+=list(variants)
            elif sys!='all':names+=['Kohler']+['Toop_'+k for k in sorted(sys.split('-'))]
            for k in names:
                for ref in ('M_archive','H_exp_archive'):
                    if k==ref:continue
                    checks.append(dict(group=group,system=sys,method=k,reference=ref,
                         **metric([q[k]-q[ref] for q in sub])))
    save('legacy_scores',checks)
    return t

def revised(legacy):
    primary=[]
    for q in read('../Deffrennes/points297.csv'):
        x={i:float(q['x'+i]) for i in q['system'].split('-')}
        m=miedema(x)
        assert abs(m-miedema(dict(reversed(list(x.items())))))<2e-6
        alts=[m,miedema(x,'Kohler')]+[miedema(x,'Toop_'+i) for i in x]
        primary.append(dict(**q,H_M_liq=m,err_M_liq=m-float(q['H_exp']),M_min=min(alts),M_max=max(alts),M_span=max(alts)-min(alts)))
    save('comparison297',primary)
    grp=[]
    for system in ('Al-Ni-Zr','Cu-Ni-Zr','Al-Cu-Zr'):
        for label in ('all','selected','CN4'):
            if label=='CN4' and system!='Cu-Ni-Zr':continue
            rows=[r for r in primary if r['system']==system and (label=='all' or (label=='selected' and r['subset']=='1') or (label=='CN4' and r['code'].startswith('CN-4.')))]
            for k in ('M_liq','CALPHAD','RK'):
                grp.append(dict(system=system,scope=label,method=k,**metric([float(r['err_'+k]) for r in rows])))
    save('metrics',grp)
    gr={r['state']:r for r in read('../../umt/partial_review/20261231T002924Z/mixing_diagnostic.csv')}
    pilot=[]
    for row in read('../Deffrennes/pilot.csv'):
        i={'CN-4.04':'657','CN-4.18':'671','CN-4.32':'685'}[row['code']]
        arc=next(r for r in legacy if r['idx']==i)
        x={el:float(row['x'+el]) for el in ['Cu','Ni','Zr']}
        h={k:miedema(x,k) for k in ['Muggianu','Kohler','Toop_Cu','Toop_Ni','Toop_Zr']}
        cell=row['coord']=='cell800'
        pilot.append(dict(id=i,code=row['code'],coord=row['coord'],T_K=row['T_K'],**x,H_exp_nominal=row['H_exp'],
                          H_M_liq=h['Muggianu'],H_CALPHAD=row['H_CALPHAD'],H_RK=row['H_RK'],
                          GRACE_r1_r2=gr[i]['H_mean'] if cell else '',GRACE_sem_screen=gr[i]['sem_sensitivity'] if cell else '',
                          M_archive_original_x=arc['M_archive'],M_rebuilt_original_x=arc['M_liq'],M_grid_span=max(h.values())-min(h.values()),**h))
    assert len(primary)==297 and len(pilot)==6
    save('pilot',pilot)
def run():
    if not __debug__:raise RuntimeError('Assertions required')
    pairs=grid()
    for x in [dict(Cu=0.,Ni=.6,Zr=.4),dict(Cu=.1,Zr=.9,Ni=0.),dict(Cu=.2,Ni=.8,Zr=0.)]:
        b={k:v for k,v in x.items() if v}
        for scheme in ['Muggianu','Kohler','Toop_Cu','Toop_Ni','Toop_Zr']:assert abs(miedema(x,scheme)-miedema(b))<1e-9
    revised(archive(pairs))
    print('Verified 61 x 101 grid values, 584 archive rows, 297 revised rows and the 3 pilot cells.')

if __name__=='__main__':run()
