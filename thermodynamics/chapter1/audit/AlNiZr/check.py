"""Al-Ni-Zr, liquid enthalpies relative to pure liquids. No parameter fitting."""
from pathlib import Path
from statistics import mean
from hashlib import sha256
import csv, itertools, math

BASE=Path(__file__).resolve().parent
OUT=BASE/'results'
OUT.mkdir(exist_ok=True)
def read(path):
    with (BASE/path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    with (OUT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in r.items()})

# SHA256SUMS.txt of AlNiZr_1565K and SHA256.txt of stage1 use different EOL.
for rel,end,h in [
 ('input/AN_137.csv','\r\n','e75b0a08a156840117f1c50f3aef292da63c5bded75bdc90791a33a40790ad1b'),
 ('input/NiZr1565.csv','\n','cfd64a3b78610fff993d5417a91126354f6b11b1365773d7e7d8e6a93216fddc'),
 ('../Deffrennes/AlNiZr_91.csv','\r\n','4d1be64f83d6fda3fca3b1355b77c5cf5151c7c1ae327077770b494a61aff834'),
 ('../Deffrennes/Hmix_forcedL.csv','\r\n','0d1998b1375bf79e91fc3d50d117127435e25f40798e24f2ce33f706d845da9d'),
 ('input/liquid.csv','\n','30ee92cc3a0c7bfab2d9f818516b5228ae6675ff38550df247e0217cd3a9c98f'),
 ('../Deffrennes/rk_subset.csv','\n','e14db7df999a2bc88c066abc4151ce87376b7dca54118b4097c8f769f35c1444')]:
    assert sha256((BASE/rel).read_text(encoding='utf8').replace('\n',end).encode()).hexdigest()==h,rel

T=1565.
PAIRS=('Al-Ni','Al-Zr','Ni-Zr')
EL=('Al','Ni','Zr')
models={'A':('AlNi-97Ans','AlZr-15Fis','NiZr-07Wan'),
        'B':('AlNi-97Ans','AlZr-20Lon','NiZr-07Wan'),
        'C':('AlNi-97Ans','AlZr-15Fis','NiZr-20Jan'),
        'D':('AlNi-97Ans','AlZr-01Wan','NiZr-07Wan'),
        'E':('AlNi-01Dup-4sl','AlZr-15Fis','NiZr-07Wan'),
        'RK':PAIRS}
db={}
for r in read('input/liquid.csv'):
    arr=db.setdefault(r['file'],[])
    assert len(arr)==int(r['k'])
    a,b,c,d=[float(r[k])/1000 for k in 'abcd']
    def g(t):return a+b*t+c*t*math.log(t)+d*t*t
    h=a-c*T-d*T*T
    assert abs(h-(g(T)-T*(g(T+.01)-g(T-.01))/.02))<1.e-7
    arr.append(h)
for r in read('../Deffrennes/rk_subset.csv'):
    if r['System'] in PAIRS: db[r['System']]=[float(r['a'+str(k)])/1000 for k in range(4)]
assert db['AlNi-01Dup-4sl']==db['AlNi-97Ans']
def terms(x,m):
    assert abs(sum(x)-1)<2e-9 and min(x)>=0
    return {p:[x[i]*x[j]*v*(x[i]-x[j])**k for k,v in enumerate(db[f])]
        for p,f,(i,j) in zip(PAIRS,models[m],[(0,1),(0,2),(1,2)])}
def H(x,m):
    return math.fsum(map(math.fsum,terms(x,m).values()))
def ws(z):
    # WS 2000 binary interpolation, z = atomic fraction of Zr
    return -130-7.45e4/T-3.89e7/T**2-464*z+6.43e4*z/T+1769*z*z-2047*z**3+811*z**4
def score(v):
    return dict(n=len(v),bias=mean(v),mae=mean(map(abs,v)),rmse=math.sqrt(mean(a*a for a in v)),nneg=sum(x<0 for x in v))
def groups(rr):
    yield 'P',rr
    for q in (.64,.36):yield f'q{q}',[r for r in rr if r['q']==q]
    for i in range(1,6):yield 'run'+str(i),[r for r in rr if r['series']==i]
    yield 'without5',[r for r in rr if r['series']!=5]
    # Same selection at all four coordinates. Largest range without a gap in Ni-Zr run 2.
    yield 'nominal_Zr_range_run2',[r for r in rr if r['in_run2_nominal']]
def main():
    ref={r['code']:r for r in read('../Deffrennes/Hmix_forcedL.csv')}
    old={r['code']:r for r in read('../Deffrennes/points297.csv') if r['system']=='Al-Ni-Zr'}
    steps=read('input/AN_137.csv')
    t={r['code']:r for r in steps if r['included']=='1'}
    allr=read('../Deffrennes/AlNiZr_91.csv')
    assert len(t)==len(allr)==len(ref)==len(old)==91
    rows=[]; validation=[]
    for r in allr:
        code=r['code']; b=t[code]; j=ref[code]; q=float(r['q']); exp=float(r['Hexp_kJmol'])
        assert float(b['DH_expt'])==exp==float(j['Hexp_kJmol']) and float(r['T_K'])==T
        nom=tuple(float(r['x'+e]) for e in EL)
        assert all(abs(x-y)<1.e-9 for x,y in zip(nom,(nom[0],q*(1-nom[0]),(1-q)*(1-nom[0]))))
        for m in models:
            h0=float(old[code]['H_RK'] if m=='RK' else j[m+'_Hmix_forcedL_kJmol'])
            validation.append(abs(H(nom,m)-h0))
        if r['status']!='P':continue
        assert int(r['n_models_L'])==5 and j['status']=='P'
        for coord,x in {'nominal':nom,'cell':tuple(int(r['N_'+e])/800 for e in EL),
                        'bath':tuple(float(r['bath_x'+e]) for e in EL),
                        'end':tuple(float(b['end_'+e]) for e in EL)}.items():
            row=dict(code=code,series=int(r['series']),q=q,coord=coord,Al=x[0],Ni=x[1],Zr=x[2],exp=exp,
                     in_run2_nominal=int(.3714<=(1-nom[1]+nom[2])/2<=.8102))
            row.update({m:H(x,m) for m in models})
            for m in ('A','RK'):
                for p,v in terms(x,m).items():
                    row[m+'_'+p]=math.fsum(v)
                    for k,y in enumerate(v):row[m+'_'+p+'_'+str(k)]=y
            z=(1-x[1]+x[2])/2
            row['z_Muggianu']=z
            for m in ('A','RK'):row[m+'_WS']=row[m]-row[m+'_Ni-Zr']+x[1]*x[2]*ws(z)
            rows.append(row)
    print('Max residual vs 91 x 6 stored values:',max(validation))
    assert max(validation)<5.1e-8 and len(rows)==75*4
    write('points.csv',rows)
    base={r['code']:r for r in rows if r['coord']=='nominal'}
    stats=[]; parts=[]; impacts=[]
    for coord in ('nominal','cell','bath','end'):
        for label,sub in groups([r for r in rows if r['coord']==coord]):
            for m in [*models,'A_WS','RK_WS']:
                shifts=[r[m]-base[r['code']][m] for r in sub]
                stats.append(dict(coord=coord,group=label,model=m,**score([r[m]-r['exp'] for r in sub]),
                    mean_shift=mean(shifts),max_abs_shift=max(map(abs,shifts))))
            if coord!='nominal':continue
            for p in PAIRS:
                for k in ['']+['_'+str(i) for i in range(5)]:
                    nm=p+k
                    if 'A_'+nm not in sub[0] and 'RK_'+nm not in sub[0]:continue
                    a=[r.get('A_'+nm,0) for r in sub]; v=[r.get('RK_'+nm,0) for r in sub]
                    parts.append(dict(group=label,pair=p,k=k[1:] or 'sum',n=len(sub),avg_A=mean(a),avg_RK=mean(v),
                        diff=mean(a)-mean(v),mean_abs_diff=mean(abs(i-j) for i,j in zip(a,v))))
            # Absolute errors are nonlinear. Average all 3! pair replacement paths (RK -> A).
            delta={p:[] for p in PAIRS}
            for path in itertools.permutations(PAIRS):
                v=[r['RK']-r['exp'] for r in sub]
                for p in path:
                    v2=[e+r['A_'+p]-r['RK_'+p] for e,r in zip(v,sub)]
                    delta[p].append(mean(map(abs,v2))-mean(map(abs,v)))
                    v=v2
            gain=mean(abs(r['A']-r['exp'])-abs(r['RK']-r['exp']) for r in sub)
            assert abs(sum(mean(i) for i in delta.values())-gain)<1.e-9
            impacts.append(dict(group=label,n=len(sub),mae_A_minus_RK=gain,**{p:mean(v) for p,v in delta.items()}))
    write('scores.csv',stats); write('pair_terms.csv',parts);write('mae_change.csv',impacts)
    binary=[]
    for r in read('input/NiZr1565.csv'):
        if r['multiphase']!='False':continue
        z=float(r['xZr']); exp=float(r['H'])
        binary.append(dict(run=r['run'],z=z,exp=exp,WS=z*(1-z)*ws(z),**{m:H((0,1-z,z),m) for m in ('A','C','RK')}))
    assert len(binary)==44
    write('binary.csv',binary)
    w=[]
    for tag,s in [('all',binary),('run2',[b for b in binary if b['run']=='2'])]:
        for m in ('A','C','RK','WS'):w.append(dict(group=tag,model=m,**score([b[m]-b['exp'] for b in s])))
    write('binary_stats.csv',w)
    fifth=[v for v in base.values() if v['series']==5]
    assert len(fifth)==18
    z=.64
    lo=max((b for b in binary if b['z']<z),key=lambda b:b['z'])
    hi=min((b for b in binary if b['z']>z),key=lambda b:b['z'])
    obs=lo['exp']+(z-lo['z'])*(hi['exp']-lo['exp'])/(hi['z']-lo['z'])
    assert (lo['z'],hi['z'])==(.6296,.6579)
    balances=[]
    for refname,h0 in [('linear_2000',obs),('WS_2000',z*(1-z)*ws(z)),('AN_5.03',float(next(b['DH_expt'] for b in steps if b['code']=='AN-5.03')))]:
        for m in models:
            hb=H((0,1-z,z),m)
            pair=[(1-r['Al'])*(hb-h0) for r in fifth]
            raw=[r[m]-r['exp'] for r in fifth]
            rest=[a-b for a,b in zip(raw,pair)]
            balances.append(dict(reference=refname,model=m,obs_NiZr=h0,Hmodel_NiZr=hb,
                total_bias=mean(raw),inherited_bias=mean(pair),addition_bias=mean(rest),
                addition_min=min(rest),addition_max=max(rest)))
    write('run5_balance.csv',balances)
    sensitivity=[]
    for m in 'AC':
        for temp in (1560.,1570.):
            shifts=[]
            for r in base.values():
                # In A and C the only non-linear T terms are in the Ni-Zr pair.
                y=r['Ni']-r['Zr']
                d=.01384+.003548*y if m=='A' else .0195
                c=0 if m=='A' else .1227
                shifts.append(r['Ni']*r['Zr']*(d*(temp*temp-T*T)-c*(temp-T))/1000)
            sensitivity.append(dict(model=m,T=temp,max_abs_change=max(map(abs,shifts)),mean_change=mean(shifts)))
    write('temperature.csv',sensitivity)
    for r in impacts:print(r)
if __name__=='__main__':main()
