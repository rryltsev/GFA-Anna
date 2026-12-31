"""Test the chapter equations against archive values. No coefficients fit to experiments."""
import re, itertools, math
from liquid import read, coefficients, miedema, combinations
from verify import save,metric
from functools import lru_cache

@lru_cache(None)
def dilution(i,j,ptt=14.2,r_factor=1.0):
    S,T,a,b,g=coefficients(i,j,False,ptt,r_factor,'chapter')
    return g*S*(1+a),g*T*(1+b)

def chapter(x,mode='Kohler',ptt=14.2,r_factor=1.0):
    """(1.1.42) on each binary side, Kohler (1.1.46) as the main projection."""
    if len(x) not in (2,3) or min(x.values())<0 or abs(sum(x.values())-1)>1e-8:raise ValueError(x)
    value=0.
    for i,j in combinations(x,2):
        if x[i]*x[j]==0:continue
        A,B=dilution(i,j,ptt,r_factor)
        if mode=='Kohler':u=x[i]/(x[i]+x[j])
        elif mode=='Muggianu':u=(1+x[i]-x[j])/2
        elif mode=='Gallego_direct':
            value+=x[i]*x[j]*(x[j]*A+x[i]*B)
            continue
        elif mode=='Toop_'+i:u=x[i]
        elif mode=='Toop_'+j:u=1-x[j]
        elif mode.startswith('Toop_') and mode[5:] in x:u=x[i]/(x[i]+x[j])
        else:raise ValueError(mode)
        value+=x[i]*x[j]*((1-u)*A+u*B)
    return value

def xyz(form):
    c={k:float(v) for k,v in re.findall('([A-Z][a-z]?)([.0-9]+)',form)}
    assert abs(sum(c.values())-1)<.00101
    return {k:v/math.fsum(c.values()) for k,v in c.items()}

def test_section(r):
    # For Cu-Ni-Zr the sections are documented in the calorimetry tables.
    # The other 9 are exploratory: round the ratio on the last two elements to 0.01.
    x=xyz(r['form'])
    a,b,c=x
    q=x[b]/(x[b]+x[c])
    if r['system']=='Cu-Ni-Zr':
        assert (a,b,c)==('Cu','Ni','Zr')
        cut=.64 if int(r['idx'])<=655 else .36
        assert abs(cut-q)<.003
    else:cut=round(q,2)
    z=float(re.findall('([A-Z][a-z]?)([.0-9]+)',r['form'])[0][1])
    return {a:z,b:(1-z)*cut,c:(1-z)*(1-cut)},cut

def stats(v):
    return dict(**metric(v),match_0p005=sum(abs(e)<=.0050000001 for e in v),within_0p01=sum(abs(e)<=.0100000001 for e in v))

def main():
    legacy=read('results/ternary427.csv')
    tests=[]; groups=[]; sensitivity=[]
    for r in legacy:
        x=xyz(r['form'])
        y,q=test_section(r)
        m=float(r['M_archive'])
        val=chapter(y)
        assert all(abs(chapter(dict(p))-val)<1e-9 for p in itertools.permutations(y.items()))
        tests.append(dict(idx=r['idx'],system=r['system'],form=r['form'],M_archive=m,M_displayed_x=chapter(x),
                          err_displayed_x=chapter(x)-m,coord='documented' if r['system']=='Cu-Ni-Zr' else 'exploratory',
                          added=next(iter(y)),q_second_of_remainder=q,M_cut=val,err_cut=val-m,M_V2_Muggianu_cut=miedema(y)))
        if r['system']=='Cu-Ni-Zr':
            variants=dict(displayed_x=chapter(x),Kohler=val,change_P_to_14p1=chapter(y,ptt=14.1),
                          Muggianu=chapter(y,'Muggianu'),Gallego_direct=chapter(y,'Gallego_direct'),
                          Toop_Cu=chapter(y,'Toop_Cu'),Toop_Ni=chapter(y,'Toop_Ni'),Toop_Zr=chapter(y,'Toop_Zr'),
                          V2_Muggianu=miedema(y),V2_Kohler=miedema(y,'Kohler'))
            sensitivity.append(dict(idx=r['idx'],q=q,xCu=y['Cu'],xNi=y['Ni'],xZr=y['Zr'],M_archive=m,**variants))
    for s in sorted({r['system'] for r in tests}):
        for k in ['displayed_x','cut']:
            a=[r['err_'+k] for r in tests if r['system']==s]
            groups.append(dict(system=s,coordinate=k,**stats(a)))
    assert len(sensitivity)==138
    checks=[]
    for label,sub in [('all',sensitivity),('Ni64',[r for r in sensitivity if r['q']==.64]),('Ni36',[r for r in sensitivity if r['q']==.36])]:
        for k in variants:
            a=[r[k]-r['M_archive'] for r in sub]
            if k=='Kohler':assert max(map(abs,a))<.005
            checks.append(dict(set=label,variant=k,**stats(a)))
    save('legacy_ternary_test',tests)
    save('legacy_ternary_summary',groups)
    save('CuNiZr_138',sensitivity)
    save('CuNiZr_variants',checks)
    b=read('results/binary157.csv')
    binary=[]
    for r in b:
        x=xyz(r['form']);h=chapter(x)
        binary.append(dict(idx=r['idx'],form=r['form'],M_archive=r['M_archive'],M_eq42=h,err=h-float(r['M_archive'])))
    save('binary_eq42',binary)
    direct=read('../CuNiZr/input/CuNiZr_119.csv')
    cn={r['idx']:r for r in sensitivity}
    primary={r['code']:r for r in read('results/comparison297.csv')}
    rows=[]; metrics=[]
    for r in direct:
        x={k:float(r['x'+k]) for k in ['Cu','Ni','Zr']}
        val=chapter(x);m=cn[r['id_A']]['M_archive']
        assert abs(val-m)<.005 and abs(val-cn[r['id_A']]['Kohler'])<1e-7
        p=primary[r['code']]
        assert abs(float(r['Hexp'])-float(p['H_exp']))<1e-8
        rows.append(dict(code=r['code'],id=r['id_A'],T_K=r['T_K'],group=r['group'],**x,H_exp=float(r['Hexp']),
                         M_archive=m,M_chapter=val,M_V2=float(p['H_M_liq']),CALPHAD_A=float(p['H_CALPHAD']),RK=float(p['H_RK'])))
    save('CuNiZr_119',rows)
    for group,sub in [('all',rows),('L',[r for r in rows if r['group']=='L']),('1566K',[r for r in rows if r['T_K']=='1566'])]:
        for method in ['M_chapter','M_V2','CALPHAD_A','RK']:
            metrics.append(dict(set=group,method=method,**metric([r[method]-r['H_exp'] for r in sub])))
    save('CuNiZr_metrics',metrics)
    pilot=[]
    for r in read('results/pilot.csv'):
        d=cn[r['id']]
        x={k:float(r[k]) for k in ['Cu','Ni','Zr']}
        h=chapter(x)
        pilot.append(dict(id=r['id'],code=r['code'],coord=r['coord'],T_K=r['T_K'],**x,H_exp_nominal=r['H_exp_nominal'],
                          M_archive_on_cut=d['M_archive'],M_chapter=h,M_chapter_minus_cut=h-d['Kohler'],M_V2_Muggianu=r['H_M_liq'],
                          CALPHAD_A=r['H_CALPHAD'],RK=r['H_RK'],GRACE_r1_r2=r['GRACE_r1_r2'],GRACE_sem_screen=r['GRACE_sem_screen']))
    save('pilot_compared',pilot)
    print('Verified 138/138 Cu-Ni-Zr archive and 119/119 audited points. Check alternate systems separately.')
    print(stats([r['err'] for r in binary]))
if __name__=='__main__':main()
