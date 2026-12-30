"""Independent COD orbit expansion and diagnostics of 950 °C secondary labels vs w10.
No inference of the actual temperature from the Li panel. All labels are kept separate.
"""
from util import *
from PIL import Image
from scipy.ndimage import label
from collections import Counter
from fractions import Fraction

old='../../w10/supp/'
s='Ir-Ni-Ta'
cif_file=old+'1523325.cif'
text=(d/cif_file).read_text()
assert '_cod_database_code               1523325' in text and '_cell_formula_units_Z            2' in text
lines=text.split('_symmetry_equiv_pos_as_xyz\n')[1].split('loop_')[0].splitlines()
assert len(lines)==48
def op(term,xyz):
    sign,var,shift=re.fullmatch(r'(-?)([xyz])([+-]1/2)?',term).groups()
    return ((-1 if sign else 1)*xyz[var]+Fraction(shift or '0'))%1
count={};check=Counter();out=[]
for line in text.split('_atom_site_U_iso_or_equiv\n')[1].splitlines():
    tag,sym,x,y,z,occ,U=line.split()
    site=dict(zip('xyz',map(Fraction,[x,y,z])))
    orbit={tuple(op(t,site) for t in L.split(',')) for L in lines}
    assert len(orbit)=={'Ir':2,'Ni':2,'Ta':6}[sym]
    for r in orbit:check[r]+=Fraction(occ)
    count[sym]=Fraction(occ)*len(orbit)
    out.append([tag,sym,len(orbit),x,y,z,occ,float(count[sym]),float(count[sym]/2),sha(cif_file)])
assert len(check)==8 and set(check.values())=={1}
assert [count[e]/8 for e in s.split('-')]==[Fraction(15,100),Fraction(10,100),Fraction(75,100)]
save('Ir_COD.csv','site element multiplicity u v w occupancy atoms_cell atoms_per_Z sha256',out)
registry=(d/'IrTaNi_cod.csv').read_text().splitlines()
assert len([r for r in registry if r.startswith('"')])==1
assert '"1523325"' in registry[-1]
def raster():
    a=np.array(Image.open(d/old/'Ir1b.png'))
    r,g,b=a[:,:,:3].transpose(2,0,1)
    mask=(r<125)&(g>100)&(b>148)
    mask[:,:90]=False;mask[750:]=False
    L,n=label(mask,np.ones((3,3)))
    ids=np.flatnonzero(np.bincount(L.ravel())>20)
    ids=ids[ids>0]
    assert len(ids)==14
    prior={int(row['id']):row for row in read('../../w10/ir_regions.csv') if row['case']=='base'}
    for i,q in enumerate(ids,1):
        v,u=np.where(L==q)
        Ni=(732-v)/580.; Ir=(u-125)/672.-Ni/2.
        x=np.column_stack([Ir,Ni,1.-Ir-Ni])
        x=x[(x>=0).all(axis=1)]
        assert int(prior[i]['count'])==len(x)
        for j,e in enumerate(s.split('-')):
            assert abs(float(prior[i][e])-x[:,j].mean())<1.e-12
        yield i,x
masks=dict(raster())
print(len(masks),'groups',sum(map(len,masks.values())),'pixels')
base={int(x['w10_id']):x['formula'] for x in read('Ir_points.csv') if x['status']=='same_as_w10_label'}
sav='https://uvelir.info/media/xvn/files/2014/01/28/187191851852e7bc4470747.pdf#page=189'
res=[];dist=[]
for i,key,formula,role in [
        (10,'A','Ir15Ni10Ta75','approximate, broad, prolonged anneal'),
        (4,'X','','broad field, no numerical coordinates'),
        (6,'Y','Ir25Ni33Ta42','reported composition'),
        (7,'Z','Ir37Ni38Ta25','reported Ta and Ir, Ni by balance')]:
    f=frac(formula,s) if formula else ['','','']
    res.append([s,950,1223.15,key,i,formula,*f,role,'secondary text only','Savitsky ed. 1984, section Ir-Ta-Ni, Fig.5.319, note 1 Bernard 1978',sav])
    if not formula:continue
    b=frac(base[i],s)
    d1=np.round((f-b)*100,6)
    for source,lab,p in [('Savitsky1984',formula,f),('w10',base[i],b)]:
        dist.append([key,i,source,lab,*np.round(p,9),*np.round((p-b)*100,6),round(np.abs(masks[i]-p).max(axis=1).min()*100,5)])
save('Ir_950.csv','system T_C T_K phase potential_w10_id formula xIr xNi xTa detail status locator URL',res)
save('Ir_950_compare.csv','phase potential_w10_id source formula xIr xNi xTa dIr_pp dNi_pp dTa_pp min_cheb_to_w10_mask_pp',dist)
print(dist)
# The additional zeta label must be treated separately from the 14 regions.
zeta=frac('Ni8Ta',s)
allmin=[(float(abs(x-zeta).max(axis=1).min()*100),i)for i,x in masks.items()]
print('closest to Ni8Ta (pp, w10_id)',sorted(allmin)[:3])
print('FCC max Ta near Ni-Ta edge [%]',100*masks[1][masks[1][:,0]<.01,2].max())
print('w10 raster sha256',sha(old+'Ir1b.png'))
print('w10 region table sha256',sha('../../w10/ir_regions.csv'))
