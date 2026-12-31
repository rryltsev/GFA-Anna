"""Paired tests on GFA-Anna D1 and the separately revised appendix. No parameter fitting."""
from pathlib import Path
from statistics import mean
from collections import Counter, defaultdict
import math, csv, sys, re, hashlib, itertools

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
if not __debug__:raise RuntimeError('Run without -O to retain consistency checks')
for line in (ROOT/'inputs.sha256').read_text(encoding='utf8').splitlines():
    h,f=line.split('  ',1)
    assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,f
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT.parent/'Miedema'))
from liquid import binary,elements

def read(name):
    with (ROOT/'input'/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def save(name,rows):
    with (OUT/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})

def group(rows,field):
    result=defaultdict(list)
    for r in rows:result[r[field]].append(r)
    return result

def terms(r):
    return [float(r[v]) for v in 'abcde']
coeff=defaultdict(list)
for r in read('coefficients.csv'):
    seq=coeff[r['system'],r['role']]
    assert len(seq)==int(r['k'])
    seq.append(terms(r))
papers={(r['system'],r['role']):r for r in read('sources.csv')}
assert set(coeff)==set(papers) and len(papers)==16
rk={r['System']:[float(r['a'+str(k)]) for k in range(4)] for r in read('rk45.csv')}
assert len(rk)==45

def cal(p,y,t,role='main'):
    if (p,role) not in coeff:return None
    xyz=coeff[p,role]
    d=1-2*y
    def value(ls):return y*(1-y)*math.fsum(v*d**k for k,v in enumerate(ls))/1000
    def gt(T):return value(a+b*T+c*T*math.log(T)+f*T*T+e/T for a,b,c,f,e in xyz)
    h=value(a-c*t-f*t*t+2*e/t for a,b,c,f,e in xyz)
    assert abs(h-(gt(t)-t*(gt(t+.01)-gt(t-.01))/.02))<1e-6
    return h

def analytic(p,y,t):
    a,b=p.split('-')
    v=binary(a,b,1-y)
    assert abs(v-binary(b,a,y))<1e-9
    q=y*(1-y)*math.fsum(v*(1-2*y)**k for k,v in enumerate(rk[p]))/1000
    return dict(V2=v,RK=q,CALPHAD=cal(p,y,t),CALPHAD_alt=cal(p,y,t,'alt'))

def chem(t):return ('NN','TN','TT')[t]

def calc():
    appendix={r['id']:r for r in read('appendix157.csv')}
    mtab={r['idx']:r for r in read('../../Miedema/results/binary157.csv')}
    states=read('md_binary.csv')
    pure={(r['form'],float(r['T_file'])):r for r in states if r['form'].isalpha()}
    history={(r['key'],float(r['T_file'])):r for r in states}
    assert len(pure)==158 and len(history)==len(states)==341
    rows=[];refs=[];occ=defaultdict(list)
    for r in read('D1_binary.csv'):
        k=r['idx']; a=appendix[k]; b=mtab[k]
        p=r['pair']; i,j=p.split('-'); t=float(r['temp']);tf=float(r['T_file']);y=float(r['xB'])
        x=dict((n,float(v)) for n,v in re.findall(r'([A-Z][a-z]?)([\d.]+)',r['form']))
        assert abs(sum(x.values())-1)<1e-8 and i<j and abs(x[j]-y)<1e-10
        assert p==a['system']==b['system']==r['system'] and a['form_A']==r['form']==b['form']
        assert float(b['xB'])==y and t==float(a['T_A'])==float(b['T_K']) and tf==float(a['T_file'])
        h,m,g=map(float,(r['H'],r['M'],r['G']))
        assert h==float(b['H_exp_archive'])==float(a['H_A'])
        assert m==float(b['M_archive'])==float(a['M_A']) and g==float(a['G_A'])==float(b['H_GRACE_archive'])
        obj=history[r['key'],tf]
        assert obj['form']==r['form'] and r['key']==a['key']
        pr1,pr2=pure[i,tf],pure[j,tf]
        for s in [obj,pr1,pr2]:assert int(s['frames'])==301 and s['block']=='binary'
        val=float(obj['H_record'])-(1-y)*float(pr1['H_record'])-y*float(pr2['H_record'])
        assert abs(val-float(r['H_rebuilt']))<1e-7 and abs(val-g)<.005000001
        for e in i,j:occ[e,tf].append(k)
        refs.append(dict(idx=k,pair=p,T_archive=t,T_file=tf,alloy=obj['key'],ref_A=pr1['key'],ref_B=pr2['key'],
                         H_alloy=float(obj['H_record']),H_A=float(pr1['H_record']),H_B=float(pr2['H_record']),
                         xB=y,Hmix_rebuilt=val,Hmix_table=g,residual=val-g))
        f=analytic(p,y,t)
        assert abs(f['V2']-float(b['M_liq']))<1e-7 and abs(f['RK']-float(r['RK']))<1e-7
        assert bool(r['C'])==(f['CALPHAD'] is not None)
        if r['C']:assert abs(f['CALPHAD']-float(r['C']))<1e-7
        if b['on_grid']=='1': assert abs(f['V2']-float(r['MD']))<=.00050001
        doi=papers.get((p,'main'),{}).get('doi','').lower()
        dref=r['D_source'].lower().removeprefix('https://doi.org/')
        ty=chem(r['pair_type'].split('-').count('переходной'))
        typ=chem(int(elements[i][-1]+elements[j][-1]))
        rows.append(dict(id=k,pair=p,xB=y,T=t,T_file=tf,reference=h,M_archive=m,GRACE=g,**f,
                      GRACE_rebuilt=val,V2_interpolated=float(r['MD']),V2_on_grid=int(b['on_grid']),
                      calc_model=papers.get((p,'main'),{}).get('model',''),source=a['source'],kind=a['kind'],
                      revised_use=a['use'],primary=int(a['primary']=='True'),old_class=r['reference_class'],
                      chemistry=ty,V2_block=typ,old_ref=r['old_ref'],same_DOI=int(bool(doi) and doi==dref),
                      V2_pair_375=int(r['source_in_375']=='True'),V2_ref_local=r['D_ref'],V2_ref_T=r['D_T'],
                      marked_T=int(abs(t-tf)<=.2),revised_MD=a['MD']))
    assert len(rows)==157 and len(occ)==111
    save('pure_check',refs)
    save('pure_reuse',[dict(element=e,T_file=t,key=pure[e,t]['key'],n=len(ids),ids=' '.join(ids))
                      for (e,t),ids in sorted(occ.items())])
    look={r['id']:r for r in rows}
    assert sorted(map(int,look))==list(range(279,436))
    assert len({(r['pair'],r['xB'],r['T']) for r in rows})==157
    assert all(not r['V2_ref_local'] or abs(float(r['V2_ref_T'])-r['T'])>.2 for r in rows)
    revised=[]
    for r in read('working94.csv'):
        p=r['system']; t=float(r['T_K']);y=float(r['x2']); h=float(r['H_kJ_mol'])
        assert p==r['el1']+'-'+r['el2'] and abs(float(r['x1'])+y-1)<1.e-9
        old=look.get(r['row'])
        if old:assert p==old['pair'] and r['row']==r['id']
        same_x=bool(old and abs(old['xB']-y)<1.e-10)
        keep_m=bool(same_x and abs(old['T']-t)<1.e-8)
        keep_g=bool(same_x and abs(old['T_file']-t)<1.e-8)
        approx_g=bool(same_x and abs(old['T_file']-t)<=.2)
        revised.append(dict(id=r['id'],pair=p,xB=y,T=t,reference=h,
                         M_archive=old['M_archive'] if keep_m else None,GRACE=old['GRACE'] if keep_g else None,
                         **analytic(p,y,t),GRACE_tol_0p2K=old['GRACE'] if approx_g else None,
                         source=r['source'],kind=r['kind'],revised_use=r['use'],revised_MD=r['MD'],
                         old_xB=old['xB'] if old else None,old_T=old['T'] if old else None,
                         T_file=old['T_file'] if old else None,dx_atpct=r['dx_atpct'],
                         plusminus=r['plusminus'],location=r['location'],url=r['url']))
    assert len({(r['pair'],r['xB'],r['T']) for r in revised})==94
    assert [sum(r[k]!=None for r in revised) for k in ('M_archive','GRACE','GRACE_tol_0p2K')]==[16,9,10]
    return rows,revised

def scalar(rows,m,func):
    grouped=group(rows,'pair')
    def val(s):return mean(func(r[m]-r['reference']) for r in s)
    def equal_x(s):return mean(val(u) for u in group(s,'xB').values())
    return (val(rows),mean(val(s) for s in grouped.values()),
            mean(val(u) for s in grouped.values() for u in group(s,'xB').values()),
            mean(equal_x(s) for s in grouped.values()))

def main():
    OUT.mkdir(exist_ok=True)
    allrows,revised=calc()
    save('archive157',allrows);save('revised94',revised)
    sa=[r for r in allrows if r['marked_T']]
    ca=[r for r in sa if r['CALPHAD']!=None]
    assert len(sa)==134 and len(ca)==95
    metrics=[];contrasts=[];delete=[];flips=[];selection=[]
    def report(label,s,methods=None,test=False):
        assert s and len(set(r['id'] for r in s))==len(s)
        if methods is None:
            methods=[m for m in ('M_archive','V2','GRACE','RK','CALPHAD') if all(r[m] is not None for r in s)]
        groups=group(s,'pair')
        for m in methods:
            assert all(r[m] is not None for r in s)
            ae=scalar(s,m,abs); bias=scalar(s,m,lambda x:x)
            metrics.append(dict(group=label,model=m,rows=len(s),pairs=len(groups),
                           compositions=len({(r['pair'],r['xB']) for r in s}),mae_rows=ae[0],mae_pairs=ae[1],
                           mae_compositions=ae[2],mae_pairs_compositions=ae[3],bias_rows=bias[0],bias_pairs=bias[1],
                           rmse_rows=math.sqrt(mean((r[m]-r['reference'])**2 for r in s))))
        if not test:return
        selection.append(dict(group=label,ids=' '.join(r['id'] for r in s),models=' '.join(methods)))
        for m,v in itertools.combinations(methods,2):
            def diff(tt):return mean(abs(r[m]-r['reference'])-abs(r[v]-r['reference']) for r in tt)
            d={p:diff(sub) for p,sub in groups.items()}
            def change(field):
                out=[]
                for val in sorted({r[field] for r in s}):
                    left=[r for r in s if r[field]!=val]
                    if not left:continue
                    z=group(left,'pair'); eq=mean(diff(q) for q in z.values())
                    delete.append(dict(group=label,one=m,two=v,removed_by=field,removed=val,rows_left=len(left),
                                       pairs_left=len(z),delta_rows=diff(left),delta_pairs=eq))
                    out.append(eq)
                return [min(out),max(out)] if out else [None,None]
            ls,us=change('pair');lq,uq=change('source')
            contrasts.append(dict(group=label,one=m,two=v,delta_rows=diff(s),delta_pairs=mean(d.values()),
                better_one=sum(vv<0 for vv in d.values()),better_two=sum(vv>0 for vv in d.values()),
                loo_pair_min=ls,loo_pair_max=us,loo_catalog_source_min=lq,loo_catalog_source_max=uq))
        if 'M_archive' in methods and 'V2' in methods:
            for m in (k for k in methods if k not in ('M_archive','V2')):
                def side(g,z):return mean(abs(r[g]-r['reference'])-abs(r[m]-r['reference']) for r in z)
                for p,u in groups.items():
                    x,y=side('M_archive',u),side('V2',u)
                    flips.append(dict(group=label,pair=p,n=len(u),other=m,M_minus_other=x,V2_minus_other=y,
                                      change=int(x*y<0),change_margin_0p05=int(x*y<0 and min(abs(x),abs(y))>.05)))
    report('archive_all',allrows,test=True)
    report('archive_with_C',[r for r in allrows if r['CALPHAD'] is not None],test=True)
    report('T',sa,test=True);report('T_C',ca,test=True)
    report('T_strict',[r for r in sa if r['T']==r['T_file']])
    report('T_direct_grid',[r for r in sa if r['V2_on_grid']])
    report('T_MD_numerical',sa,['V2','V2_interpolated','GRACE','GRACE_rebuilt'])
    for field in ['chemistry','V2_block','old_class','kind','source','pair','primary','V2_pair_375']:
        for k,g in sorted(group(sa,field).items()):report('T_'+field+'_'+str(k),g)
    for field in ['chemistry','V2_block','same_DOI','kind','primary']:
        for k,g in sorted(group(ca,field).items()):report('T_C_'+field+'_'+str(k),g)
    for n,label in [(1,'singletons'),(2,'repeated')]:
        cnt=Counter(r['pair'] for r in sa)
        report('T_'+label,[r for r in sa if min(cnt[r['pair']],2)==n])
    report('T_without_WS',[r for r in sa if r['source']!='WS'])
    report('T_without_secondary',[r for r in sa if r['kind'] not in ('Вторичный источник','Не подтверждено')])
    for label,source in [('T_C',ca),('revised',revised)]:
        for p in sorted({r['pair'] for r in source if r['CALPHAD_alt'] is not None}):
            report(label+'_alt_'+p,[r for r in source if r['pair']==p],['V2','RK','CALPHAD','CALPHAD_alt'])
    report('revised94',revised,test=True)
    report('revised_no_Sm',[r for r in revised if r['pair']!='Al-Sm'])
    for field in ['pair','revised_use']:
        for k,g in sorted(group(revised,field).items()):report('revised_'+field+'_'+str(k),g)
    for k,g in sorted(group([r for r in revised if r['pair']=='Al-Sm'],'T').items()):
        report('revised_Sm_'+str(int(k)),g)
    report('revised_M16',[r for r in revised if r['M_archive'] is not None],test=True)
    report('revised_exact9',[r for r in revised if r['GRACE'] is not None],test=True)
    report('revised_near10',[r for r in revised if r['GRACE_tol_0p2K'] is not None],
           ['M_archive','V2','GRACE_tol_0p2K','RK','CALPHAD'],test=True)
    save('scores',metrics);save('paired',contrasts);save('influence',delete);save('flips',flips)
    save('sets',selection)
    save('repeats',[r for r in sa if sum(q['pair']==r['pair'] and q['xB']==r['xB'] for q in sa)>1])
    cu=sorted((r for r in revised if r['GRACE'] is not None),key=lambda t:t['xB'])
    assert all(r['pair']=='Cu-In' and r['T']==1229 for r in cu)
    sign=[]
    for m in ['reference','M_archive','V2','GRACE','RK','CALPHAD']:
        roots=[(r['xB'],s['xB'],r['xB']-(s['xB']-r['xB'])*r[m]/(s[m]-r[m]))
               for r,s in zip(cu,cu[1:]) if r[m]*s[m]<0]
        lo,hi,cross=roots[0] if len(roots)==1 else (None,None,None)
        sign.append(dict(model=m,negative=sum(r[m]<0 for r in cu),positive=sum(r[m]>0 for r in cu),
                    opposite_sign=sum(r[m]*r['reference']<0 for r in cu),xIn_low=lo,xIn_high=hi,
                    interpolated_zero=cross,mean_error=mean(r[m]-r['reference'] for r in cu)))
    save('CuIn_sign',sign)
    for row in metrics:
        if row['group'] in ('T','T_C','revised94','revised_exact9','revised_M16'):
            print(row['group'],row['model'],row['rows'],row['pairs'],*(round(row[k],4) for k in ['mae_rows','mae_pairs','mae_pairs_compositions']))
if __name__=='__main__':main()
