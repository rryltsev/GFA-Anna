"""Matched comparisons for chapter 1. Offline, stdlib, kJ/mol atoms."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict, Counter
from statistics import fmean
import math, re, hashlib,csv
root=Path(__file__).resolve().parent
if not __debug__:raise ValueError('Run without optimization')
for line in (root/'inputs.sha256').read_text().splitlines():
    checksum,name=line.split('  ')
    assert hashlib.sha256((root/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==checksum,name
from liquid import miedema
out=root/'results'
out.mkdir(exist_ok=True)
def read(name):
    with (root/'input'/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
    with (out/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})
def index(rows,k):
    a={r[k]:r for r in rows}
    assert len(a)==len(rows)
    return a
def eq(a,b,tol=1.e-7):assert abs(float(a)-float(b))<tol,(a,b)
def parse(r):
    x={k:float(v) for k,v in re.findall(r'([A-Z][a-z]*)([0-9.]+)',r['form'])}
    assert len(x)==3 and set(x)==set(r['system'].split('-')) and min(x.values())>=0
    return {k:v/sum(x.values()) for k,v in x.items()}
def counts(x,rule='last'):
    n={k:round(800*v) for k,v in x.items()}
    if rule=='largest':k=max(x,key=x.get)
    elif rule=='first':k=next(iter(x))
    else:k=list(x)[2]
    n[k]+=800-sum(n.values())
    return n
def fractions(n):
    assert sum(n.values())==800 and min(n.values())>0
    return {k:v/800 for k,v in n.items()}
def fmt(x):return ' '.join(f'{k}={v}' for k,v in x.items())
rk={r['System']:[float(r['a'+str(i)])/1000 for i in range(4)] for r in read('rk.csv')}
def prediction(x):
    return sum(x[i]*x[j]*sum(v*(x[i]-x[j])**k for k,v in enumerate(rk[i+'-'+j]))
               for i,j in combinations(sorted(x),2))
an=[r for r in read('AN_parameters.csv') if r['file'] in ('AlNi-97Ans','AlZr-15Fis','NiZr-07Wan')]
def cal(x,T):
    if 'Cu' in x: # CuNiZr/audit.py, working A
        a,b,c=[x[k] for k in ('Cu','Ni','Zr')]
        cn=a*b*(12048.61-1861.61*(a-b))
        cz=a*c*(-67897.6-5634.86*(a-c))
        nz=b*c*(-232280.21+.01384*T*T+(-88738.49+.003548*T*T)*(b-c)+23758*(b-c)**2)
        return (cn+cz+nz+a*b*c*(-88930*a+73360*b-85000*c))/1000
    total=0.
    for r in an:
        i,j=r['pair'].split('-')
        total+=x[i]*x[j]*(x[i]-x[j])**int(r['k'])*(float(r['a'])-float(r['c'])*T-float(r['d'])*T*T)
    return total/1000
def archive():
    md=read('md.csv')
    log={(r['key'],r['T_file']):r for r in md}
    assert len(log)==len(md)
    refs={(r['form'],r['T_file']):r for r in md if len(r['form'])<3}
    old=index(read('archive427.csv'),'idx')
    assert len(old)==427
    rows=[]
    for d in read('D2_ternary.csv'):
        key=d['idx']; r=old[key]
        assert r['form']==d['form'] and r['system']==d['system']
        eq(r['H_GRACE_archive'],d['G']);eq(r['H_exp_archive'],d['H'])
        x=parse(d); n=counts(x); cell=fractions(n)
        T=d['T_file'];m=log[d['key'],T]
        assert m['form']==r['form'] and m['frames']=='301'
        assert all(refs[k,T]['frames']=='301' for k in x)
        eq(m['H_record'],d['H_record'])
        def h(y):return float(m['H_record'])-sum(float(refs[k,T]['H_record'])*v for k,v in y.items())
        eq(h(x),d['H_rebuilt']);eq(prediction(x),d['RK']);eq(miedema(x),r['M_liq'])
        oldg=float(d['G'])
        eq(h(cell),oldg,.005)
        rows.append(dict(code=key,system=d['system'],form=d['form'],T=int(d['temp']),T_md=int(T),
            source=d['old_ref'],reference=float(d['H']),counts=fmt(n),key=d['key'],GRACE=oldg,
            GRACE_nominal=h(x),GRACE_cell=h(cell),err_nominal=h(x)-oldg,err_cell=h(cell)-oldg,
            err_largest=h(fractions(counts(x,'largest')))-oldg,err_first=h(fractions(counts(x,'first')))-oldg,
            M=miedema(cell),RK=prediction(cell),
            CALPHAD=cal(cell,int(T)) if d['system']=='Al-Ni-Zr' else '',M_unchecked=r['unverified_pairs'],
            RK_known=d['known'],C2_nominal=d['C'],C3_nominal=d['C3'],T_ok=int(T==d['temp'])))
    save('archive427.csv',rows)
    return index(rows,'code')
def ternary(archive):
    pilots=index(read('pilot.csv'),'code')
    measured=index(read('models29.csv'),'code')
    assert len(measured)==29 and set(pilots)<=set(measured)
    meta=index(read('AN91.csv')+read('CN119.csv')+read('AC_steps.csv'),'code')
    rows=[];cellrows=[]
    archive_links=defaultdict(list)
    for a in archive.values():
        archive_links[a['system'],a['T_md'],tuple(sorted(a['counts'].split()))].append(a['code'])
    for r in read('nominal297.csv'):
        key=r['code'];s=r['system'];f=meta[key];T=int(r['T_K'])
        eq(T,f['T_K'])
        x={k:float(r['x'+k]) for k in s.split('-')}
        eq(prediction(x),r['H_RK']);eq(miedema(x),r['H_M_liq'])
        if 'Ni' in x:eq(cal(x,T),r['H_CALPHAD'],1.e-5)
        n={k:int(f['N_'+k]) for k in x};cell=fractions(n)
        i=f.get('matching_row',f.get('id_A',''));d=archive.get(i)
        if d:
            assert d['system']==s
            old=counts(parse(d))
            if s=='Cu-Ni-Zr':
                eq(f['archive_T'],d['T_md'])
                assert all(old[k]==int(f['archive_'+k]) for k in x)
        status='phase_excluded' if r['subset']=='0' else (
            'pilot' if key in pilots else 'old_T_and_x_unmatched' if s=='Al-Cu-Zr' else
            'new_series' if s=='Cu-Ni-Zr' and T==1566 else
            'no_cell_link' if not d or old!=n else 'different_T' if d['T_md']!=T else 'archive_check')
        matches=archive_links[s,T,tuple(sorted(fmt(n).split()))]
        if r['subset']=='1':
            assert bool(matches)==(status=='archive_check') and (not matches or i in matches)
        base=dict(code=key,system=s,T=T,reference=float(r['H_exp']),cal_model=r['CALPHAD_model'],
                  screen=r['screen'],subset=int(r['subset']),counts=fmt(n),status=status,archive_id=i,
                  archive_xT_matches=' '.join(matches),
                  old_T_md=d['T_md'] if d else '',old_ref=d['reference'] if d else '',
                  same_old_cell=int(old==n) if d else '',GRACE='',SEM='',
                  thermal_flags=measured[key]['thermal_flags'] if key in measured else '')
        rows.append(dict(**base,coord='nominal',M=float(r['H_M_liq']),RK=float(r['H_RK']),CALPHAD=float(r['H_CALPHAD'])))
        if status in ('pilot','new_series','archive_check'):
            c=dict(**base,coord='cell800',M=miedema(cell),RK=prediction(cell),CALPHAD=cal(cell,T))
            if key in pilots:
                u=pilots[key];assert u['id']==i and all(int(u['N_'+k])==n[k] for k in n)
                eq(u['T_K'],T);eq(u['H_exp_nominal'],c['reference'])
                eq(u['CALPHAD_A'],c['CALPHAD']);eq(u['Deffrennes_RK'],c['RK'])
                c.update(GRACE=float(u['GRACE']),SEM=float(u['SEM_GRACE']))
            if status in ('pilot','new_series'):
                v=measured[key]
                assert v['id']==i and all(int(v['N_'+k])==n[k] for k in n)
                for src,col in [('T_K','T'),('experiment','reference'),('M_V2_Muggianu','M'),
                                ('RK','RK'),('CALPHAD_A','CALPHAD')]:
                    eq(v[src],c[col])
                if key in pilots:
                    eq(v['GRACE'],c['GRACE']);eq(v['SEM_GRACE'],c['SEM'])
                c.update(GRACE=float(v['GRACE']),SEM=float(v['SEM_GRACE']))
            if status=='archive_check':c['GRACE']=d['GRACE']
            cellrows.append(c)
    assert len(rows)==297 and sum(r['subset'] for r in rows)==141
    assert Counter(r['status'] for r in cellrows)==dict(pilot=3,new_series=26,archive_check=22)
    save('nominal297.csv',rows);save('cell51.csv',cellrows)
    return rows,cellrows
def binary(name):
    rows=[]
    for r in read(name):
        T=float(r['T']);oldT=r['T_file']
        i,j=r['pair'].split('-')
        eq(miedema({i:1-float(r['xB']),j:float(r['xB'])}),r['V2'])
        rows.append(dict(code=r['id'],system=r['pair'],xB=float(r['xB']),T=T,
            reference=float(r['reference']),M=float(r['V2']),RK=float(r['RK']),GRACE=r['GRACE'],
            CALPHAD=r['CALPHAD'],T_file=oldT,md_action=r.get('revised_MD',''),source=r['source']))
    return rows
def group(rows):
    g=defaultdict(list)
    for r in rows:g[r['system']].append(r)
    return dict(sorted(g.items()))
def al_pilot(nominal):
    # The nine UMT cells have no exact link in the archived simulations.
    from_umt = root.parents[1]/'umt/al1565/comparison/models9.csv'
    records = index(nominal, 'code')
    selected = []
    with from_umt.open(encoding='utf-8-sig',newline='') as f:
        for v in csv.DictReader(f):
            key = v['id']
            a = records[key]
            assert a['system']=='Al-Ni-Zr' and a['status']=='no_cell_link' and a['subset']==1
            assert a['T']==int(v['T_K'])==1565 and a['cal_model']=='AN-A'
            n = {e:int(v['N_'+e]) for e in ('Al','Ni','Zr')}
            assert fmt(n)==a['counts']
            x = fractions(n)
            eq(v['experiment'], a['reference'])
            eq(miedema(x), v['Miedema_V2'])
            eq(prediction(x), v['Deffrennes_V2_RK'])
            eq(cal(x,1565), v['CALPHAD_A'])
            selected.append(dict(a, coord='cell800', M=miedema(x),RK=prediction(x),CALPHAD=cal(x,1565),
                                 GRACE=float(v['GRACE']),SEM=float(v['SEM']),thermal_flags=v['flags']))
    assert len(index(selected,'code'))==9 and sum(bool(t['thermal_flags']) for t in selected)==3
    return selected

def report():
    a=archive();tr,cell=ternary(a);bi=binary('revised94.csv');old=binary('archive157.csv')
    save('binary94.csv',bi)
    an9=al_pilot(tr)
    common=[];scores=[];coverage=[]
    for stage,rows in [('B157',old),('T427',list(a.values())),('B94',bi),('T297',tr)]:
        for sys,part in group(rows).items():
            new=stage=='T297';b=stage.startswith('B')
            coverage.append(dict(stage=stage,system=sys,n=len(part),
                M_checked=sum(not r.get('M_unchecked') for r in part),RK=len(part),
                CALPHAD=sum(r['CALPHAD']!='' for r in part) if stage!='T427' else '',
                C2_legacy=sum(bool(r['C2_nominal']) for r in part) if stage=='T427' else '',
                C3_legacy=sum(bool(r['C3_nominal']) for r in part) if stage=='T427' else '',
                phase_subset=sum(r['subset'] for r in part) if new else '',
                archive_matching=sum(r['status']=='archive_check' if new else r['T_ok'] if not b else
                  (r['GRACE']!='' and abs(float(r['T_file'])-r['T'])<1e-8) for r in part),
                accepted_GRACE=sum(r.get('status') in ('pilot','new_series') and not r.get('thermal_flags') for r in part),
                monitored_GRACE=sum(r.get('status') in ('pilot','new_series') and bool(r.get('thermal_flags')) for r in part)))
    an_cover,=[r for r in coverage if r['stage']=='T297' and r['system']=='Al-Ni-Zr']
    an_cover['accepted_GRACE']=sum(not r['thermal_flags'] for r in an9)
    an_cover['monitored_GRACE']=sum(bool(r['thermal_flags']) for r in an9)
    save('coverage.csv',coverage)
    def score(label,rows,models,regime):
        for r in rows:
            assert all(r[k]!='' for k in models)
            common.append(dict(selection=label,regime=regime,system=r['system'],code=r['code'],
                T=r['T'],reference=r['reference'],M=r['M'],GRACE=r['GRACE'] if 'GRACE' in models else '',
                RK=r['RK'],CALPHAD=r['CALPHAD'] if 'CALPHAD' in models else ''))
        grouped=group(rows)
        for method in models:
            def err(part):return [float(r[method])-r['reference'] for r in part]
            def mae(part):return fmean(map(abs,err(part)))
            for key,part in [('ALL',rows),*grouped.items()]:
                e=err(part)
                scores.append(dict(selection=label,regime=regime,system=key,method=method,n=len(part),
                   systems=len(group(part)),mae_rows=mae(part),mae_systems=fmean(mae(z) for z in group(part).values()),
                   bias=fmean(e),rmse=math.sqrt(fmean(x*x for x in e))))
    base=['M','GRACE','RK'];four=base+['CALPHAD'];support=['M','RK','CALPHAD']
    cn29=[r for r in cell if r['T']==1566 and r['system']=='Cu-Ni-Zr']
    assert len(cn29)==29 and {r['archive_id'] for r in cn29 if r['thermal_flags']}=={'673','674','681','682'}
    score('T_CN29',cn29,four,'all_with_flags')
    score('T_CN25',[r for r in cn29 if not r['thermal_flags']],four,'no_primary_thermal_flags')
    score('T_AN9',an9,four,'pilot_with_flags')
    score('T_AN6',[r for r in an9 if not r['thermal_flags']],four,'no_primary_thermal_flags')
    score('T_pilot', [r for r in cell if r['status']=='pilot'],four,'checked')
    score('T_archive22',[r for r in cell if r['status']=='archive_check'],four,'diagnostic')
    score('AN_same_cells_old_ref',[dict(r,reference=r['old_ref']) for r in cell
            if r['status']=='archive_check' and r['system']=='Al-Ni-Zr'],four,'old_table_diagnostic')
    score('B_archive9',[r for r in bi if r['GRACE']!=''],four,'diagnostic')
    score('B94',bi,support,'no_MD')
    score('T141',[r for r in tr if r['subset']],support,'no_MD')
    score('T297',tr,support,'no_MD_all_phases')
    score('T29',[r for r in cell if r['T']==1566],support,'no_MD')
    native=[r for r in a.values() if r['T_ok'] and not r['M_unchecked']]
    score('T_old',native,base,'old_table_diagnostic')
    score('T_old_AN_A',[r for r in native if r['CALPHAD']!=''],four,'old_table_diagnostic')
    for tol,label in [(1.e-8,'B_old'),(.2000001,'B_old_tol')]:
        subset=[r for r in old if abs(r['T']-float(r['T_file']))<=tol]
        score(label,subset,base,'old_table_diagnostic')
        score(label+'_C',[r for r in subset if r['CALPHAD']!=''],four,'old_table_diagnostic')
    save('comparisons.csv',common);save('scores.csv',scores)
    for k in ('nominal','cell','largest','first'):
        print(k,sum(abs(r['err_'+k])<.005 for r in a.values()),max(abs(r['err_'+k]) for r in a.values()))
    print('T297',Counter(r['status'] for r in tr))
    print('T427',len(set((r['system'],r['T_md'],r['counts']) for r in a.values())))
    for r in scores:
        if r['system']=='ALL':print(*[r[k] for k in ['selection','method','n','systems']],round(r['mae_rows'],3),round(r['mae_systems'],3))
if __name__=='__main__':report()
