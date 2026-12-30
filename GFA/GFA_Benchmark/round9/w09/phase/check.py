"""Validate digitized curves and evidence locally, without changing any phase input file."""
import csv, math, hashlib, json, re
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from PIL import Image
root=Path(__file__).resolve().parent
def get(name):
    with (root/name).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))
def save(name, fields, rows):
    with (root/name).open('w', encoding='utf-8-sig', newline='') as handle:
        w=csv.writer(handle)
        w.writerow(fields.split())
        w.writerows(rows)
def sha(name):
    return hashlib.sha256((root/name).read_bytes()).hexdigest()
assert sha('polygons.csv').upper()=='5F79E5178D5A4BDC8883B3A812053D284379B58209E595D90DEC3A95E14B8013'
for name in ('polygons.csv','other.csv','dots1473.csv'):
    print(name,sha(name))
records=[json.loads(row) for row in (root/'download.jsonl').read_text(encoding='utf-8-sig').splitlines()]
src={r['path']:r for r in records if r['status']==200}
for name,r in src.items():
    assert sha(name)==r['sha256'],name
print('matching downloaded records',len(src))
keys=('xCo','xNi','xTa')
axes={1375:(235.269,2090.121,1847.895,1162.625,241.570),1200:(235.171,2090.135,1847.167,1162.632,241.471)}
for r in get('other_axes.csv'):
    axes[int(r['T_K'])]=tuple(float(r[key]) for key in ('xCo_px','xNi_px','y0_px','xTa_px','yTa_px'))
sets=defaultdict(list)
details={(int(r['T_K']),r['phase'],int(r['index'])): r for r in get('digitization.csv')}
for name in ('polygons.csv','other.csv'):
    rows=get(name)
    for r in rows:
        t,p,k=int(r['T_K']),r['phase'],int(r['index'])
        assert r['system']=='Co-Ni-Ta' and r['source'] in src
        assert k==len(sets[t,p])
        co,ni,ta=(float(r[key]) for key in keys)
        assert min(co,ni,ta)>=0 and abs(co+ni+ta-1)<2e-10
        x0,x1,y0,xt,yt=axes[t]
        dx=float(r['x_px'])-(x0*co+x1*ni+xt*ta)
        dy=float(r['y_px'])-(y0*(co+ni)+yt*ta)
        if name=='polygons.csv':
            d=details[t,p,k]
            dx-=float(d['edge_dx_px'])
            if p in ('mu','Ta2'):
                assert d['detail']==('curve' if p=='mu' and k==6 else 'open_circle')
        assert abs(dx)<.0051 and abs(dy)<.00051,(name,t,p,k,dx,dy)
        sets[t,p].append((co,ni,ta))
    print(name,'rows',len(rows))
def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
def edges(X):
    return zip(X,X[1:]+X[:1])
def hit_line(X):
    """Intersect polygon with xNi-xCo=0.02, not a sample point."""
    sec=[]
    for a,b in edges(X):
        ca=a[1]-a[0]-.02
        cb=b[1]-b[0]-.02
        if abs(ca)<1e-9: sec.append(a[2])
        elif abs(cb)>1e-9 and ca*cb<0:sec.append(a[2]+(b[2]-a[2])*ca/(ca-cb))
    assert len(sec)==2,sec
    return min(sec),max(sec)
allrows=[]
for t in sorted(axes):
    groups={p:X for (u,p),X in sets.items() if u==t}
    assert len(groups)=={1375:10,1200:9}.get(t,2)
    paths=[e for X in groups.values() for e in edges(X)]
    for k,(a,b) in enumerate(paths):
        for c,d in paths[k+1:]:
            assert not(cross(a,b,c)*cross(a,b,d)<0 and cross(c,d,a)*cross(c,d,b)<0)
    areas={}
    for p,X in groups.items():
        assert len(set(X))==len(X)
        s=sum(a[0]*b[1]-a[1]*b[0] for a,b in edges(X))
        assert s<0
        areas[p]=-s*100
    print(t,'polygons',len(groups),'one-phase projected area %',round(sum(areas.values()),4))
    X=groups['mu']
    Y=groups['Ta2']
    lo,hi=hit_line(X)
    bot,top=hit_line(Y)
    f=lambda Z: (min(v[2] for v in Z),max(v[2] for v in Z))
    assert f(X)[1]<f(Y)[0]
    if t in (1200,1375):
        counts=Counter(r['detail'] for (u,p,k),r in details.items() if u==t)
        print(t,dict(counts),'max binary correction px',max(abs(float(r['edge_dx_px'])) for (u,p,k),r in details.items() if u==t))
    else:
        fit={ (r['phase'],r['side']):float(r['Ta']) for r in get('other_fit.csv') if int(r['T_K'])==t}
        for key,v in zip([('mu','lower'),('mu','upper'),('Ta2','lower'),('Ta2','upper')],[lo,hi,bot,top]):
            assert abs(fit[key]-v)<1e-9
    allrows.append([t,*[round(100*v,5) for v in (*f(X),*f(Y),lo,hi,bot,top,(.98-hi)/2,(1.02-hi)/2)]])
save('crossings.csv','T_K mu_Ta_min_pct mu_Ta_max_pct Ta2_Ta_min_pct Ta2_Ta_max_pct line_mu_lower_Ta_pct line_mu_upper_Ta_pct line_Ta2_lower_Ta_pct line_Ta2_upper_Ta_pct line_mu_upper_Co_pct line_mu_upper_Ni_pct',allrows)
for r in allrows: print(*r)
widths=[]
for t,n,y1,y2 in [(1375,13,967,988),(1200,15,984,1001)]:
    A=np.asarray(Image.open(root/f'ShaLarge{n}.jpg').convert('L'))
    x0,x1,y0,xt,yt=axes[t]
    c=np.arange(1050,1191)
    M=A[y1:y2,c]<120
    assert M.any(axis=0).all()
    upper=np.argmax(M,axis=0)+y1
    lower=y2-1-np.argmax(M[::-1],axis=0)
    centers=(upper+lower)/2
    line=sets[t,'mu'][:5]
    xmu=np.array([co*x0+ni*x1+ta*xt for co,ni,ta in line])
    ymu=np.array([y0-ta*(y0-yt) for co,ni,ta in line])
    expected=np.interp(c,xmu,ymu)
    pxerr=centers-expected
    widths.append([t,n,len(c),np.median(upper),np.median(lower),np.median(centers),
        round(np.median(expected),3),round(np.median(pxerr),3),
        round(-np.median(pxerr)*100/(y0-yt),4),round(abs(pxerr).max(),3)])
    print('mu width check',*widths[-1])
save('widths.csv','T_K fig columns upper_px lower_px center_px nodes_px offset_px Ta_change_pct abs_offset_max_px',widths)
dots=get('dots1473.csv')
assert Counter(r['symbol'] for r in dots)=={'tie-line':8,'tie-triangle':2}
X=[tuple(float(r[k]) for k in ('Co','Ni','Ta')) for r in dots if r['phase']=='mu' and r['side']=='upper']
assert len(X)==2
print('1473 upper mu: hypothetical straight interpolation between tie endpoints at Ni-Co=.02, Ta %',round(hit_line(X)[0]*100,5))
# Independent check of centres, without substituting new points into any input.
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
z=np.array(Image.open(root/'largeS0966979518311439-15.jpg').convert('L'),float)
circs=[]
for row in dots:
    if row['symbol']!='tie-line':continue
    x,y=map(float,[row['x_px'],row['y_px']])
    th=np.arange(0,2*np.pi,.025)[:,None]
    r=np.arange(8,17,.05)[None,:]
    x1=x+r*np.cos(th);y1=y+r*np.sin(th)
    im=map_coordinates(z,[y1,x1],order=1)
    i,j=np.where((im[:,:-1]<128)&(im[:,1:]>=128))
    px=x1[i,j];py=y1[i,j]
    p=least_squares(lambda u:np.hypot(px-u[0],py-u[1])-u[2],[x,y,11],loss='soft_l1',f_scale=.25)
    u,v,radius=p.x
    assert max(abs(u-x),abs(v-y))<1 and len(px)>205
    circs.append([row['phase'],row['side'],int(x),int(y),*np.round([u,v,radius,u-x,v-y],3),len(px)])
print('1473 control: independent circle-fit max absolute axis offset, px',max(max(abs(a[7]),abs(a[8])) for a in circs))
save('circle_check.csv','phase side x_px y_px fit_x fit_y radius_px dx_px dy_px dark_to_light_samples',circs)
def sites(name):
    s=(root/name).read_bytes().decode('utf-8',errors='replace').split('_atom_site_label',1)[1].split('loop_',1)[0]
    return [r.split() for r in s.splitlines() if r.strip() and not r.strip().startswith('_')]
A=sites('Dy3Co4Al12_archive.cif')
assert A==sites('1548777.cif')
def atom_count(records,ix,weight):
    total=Counter()
    for row in records:
        total[row[1]]+=float(row[ix].split('(')[0])*weight(row)
    return [total[k] for k in ('Al','Co','Dy')]
q=atom_count(A,7,lambda r:24/int(r[8]))
assert np.allclose(q,[23.48,8.52,6])
print('P63/mmc Al Co Dy per cell',q)
q=atom_count(sites('1523889.cif'),5,lambda r:1 if r[1]=='Dy' else 3 if r[2]=='0.5' else 2)
assert np.allclose(q,[1.,4.,1.])
print('P6/mmm Al Co Dy per cell',q)
assert sha('other.csv')=='8feb912b97faecc612ebdaec30e09407a8a8fd7c5846b239b504b7c565868503'
assert sha('cal.csv')=='8e98ac3f3d1a1c1eb6c6dc7847338fe9104d73e1a05a7075ce388bcf933114f1'
print('CALPHAD diagram check',sha('cal.csv'))
cal_ax={int(r['T_K']):tuple(float(r[k]) for k in ('xCo_px','xNi_px','y0_px','xTa_px','yTa_px')) for r in get('cal_axes.csv')}
fits={(int(r['T_K']),r['phase'],r['side']):float(r['Ta']) for r in get('cal_fit.csv')}
cal_sets=defaultdict(list)
for r in get('cal.csv'):
    t,p,k=int(r['T_K']),r['phase'],int(r['index'])
    assert r['system']=='Co-Ni-Ta' and r['source'] in src
    assert k==len(cal_sets[t,p])
    co,ni,ta=(float(r[key]) for key in keys)
    assert min(co,ni,ta)>=0 and abs(co+ni+ta-1)<2e-10
    x0,x1,y0,xt,yt=cal_ax[t]
    assert abs(float(r['x_px'])-(x0*co+x1*ni+xt*ta))<.00051
    assert abs(float(r['y_px'])-(y0*(co+ni)+yt*ta))<.00051
    cal_sets[t,p].append((co,ni,ta))
cal_out=[]
for t in sorted(cal_ax):
    X,Y=cal_sets[t,'mu'],cal_sets[t,'Ta2']
    assert len(set(X))==len(set(Y))==len(X)==len(Y)==50
    paths=list(edges(X))+list(edges(Y))
    for k,(a,b) in enumerate(paths):
        for c,d in paths[k+1:]:
            assert not(cross(a,b,c)*cross(a,b,d)<0 and cross(c,d,a)*cross(c,d,b)<0)
    assert f(X)[1]<f(Y)[0]
    values=(*hit_line(X),*hit_line(Y))
    for key,v in zip([('mu','lower'),('mu','upper'),('Ta2','lower'),('Ta2','upper')],values):
        assert abs(fits[t,*key]-v)<1e-9
    cal_out.append([t,*[round(100*v,5) for v in (*f(X),*f(Y),*values)]])
save('cal_crossings.csv','T_K mu_Ta_min_pct mu_Ta_max_pct Ta2_Ta_min_pct Ta2_Ta_max_pct line_mu_lower_Ta_pct line_mu_upper_Ta_pct line_Ta2_lower_Ta_pct line_Ta2_upper_Ta_pct',cal_out)
print(*cal_out,sep='\n')
dy=[]
def add(formula,tag,doi,locator,anneal='',remarks=''):
    n={k:float(v or '1') for k,v in re.findall(r'(Al|Co|Dy)([0-9.]*)',formula)}
    assert set(n)=={'Al','Co','Dy'}
    dy.append(['Al-Co-Dy',formula,*[round(n[k]/sum(n.values()),10) for k in ('Al','Co','Dy')],tag,anneal,doi,locator,remarks])
add('Dy3Co4.26Al11.74','single_crystal_refined','10.1016/j.intermet.2017.07.005','Dy3Co4Al12_archive.cif / COD 1548777','973 K 2 weeks','x=0.260(11) on 2b. 293(2) K structure. Dataset 10.17632/pjk3gshszy.2')
add('Dy2Co3Al9','single_crystal_nominal','10.1103/PhysRevMaterials.2.084406','Dy239.pdf p.2 Section II and Fig.1','','Czochralski. Room-temperature XRD. Stoichiometric charge.')
add('DyCoAl','powder_nominal','10.1016/j.jmmm.2025.173290','Dy111.jpg Fig.1 and Experimental','1123 K 10 days','Powder XRD. Compare neutron results 10.1063/1.3335815.')
add('DyCo4Al','substitution_model','10.1063/1.344838','1523889.cif sites 2c and 3g','','CaCu5 type. Co/Al 0.8/0.2 at both sites in COD record.')
add('Dy6Co2Al','family_nominal','10.1515/znb-2018-0153','Dy6_o.json abstract','','RE subset Gd-Tm. No Dy-specific occupancy or limit claimed.')
for i in (2,4,6,8,10):
    add(f'DyCo{2-2*i/100:g}Al{2*i/100:g}','substitution_nominal','10.1016/S0925-8388(02)00848-4','Liu et al. abstract Dy(Co1-xAlx)2','','x=%g. Laves sample, not a solubility limit.'%(i/100))
assert len(set(tuple(r[2:5]) for r in dy))==len(dy)
save('Dy_partial.csv','system formula xAl xCo xDy evidence annealed DOI locator limit',dy)
print('Partial Al-Co-Dy structural positions',len(dy),'disjoint after normalization')
print('All checks passed.')
