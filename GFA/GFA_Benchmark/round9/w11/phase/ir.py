"""Temperature and constraints from the original book chapter, compared with the separate Li raster."""
from util import *
import pymupdf as pdf
from itertools import combinations,product
from collections import defaultdict

s='Ir-Ni-Ta'
file='TaChapter.pdf'
ref='10.1007/978-94-007-7587-9_6'
with pdf.open(d/file) as doc:
    assert ref in doc[0].get_text()
    t=doc[45].get_text().split('Ta–Ir–Ni\n')[1].split('[247]')[0]
    for k in ['900','Ta5Ir4Ni11','Ta15Ir3Ni2','Ta3Ir0.6Ni0.4','Ta8Ir5Ni7','Ta5Ir8Ni7','20–30','47–65','10–27','65–70','7–20','15–20','Ni8±xTa','Ni3±xTa','NiTa2+x']:
        assert k in t,k
    assert 'Bernard VB, Kuprina VV, Burnasheva VV (1973)' in doc[63].get_text()
ir=read('../../w10/ir_regions.csv')
base={int(r['id']):r for r in ir if r['case']=='base'}
assert set(base)==set(range(1,15))
src=[file,'Table 6.4 p.431, ref.[247] p.449',ref,url(file,46),sha(file)]
# (w10_id, phase, reported nominal formula, limits %, status)
entries=[
 (1,'fcc_(Ni,Ir)','',{},'terminal'),
 (2,'kappa_Ni3Ta','Ni3Ta',{},'binary_nominal_only'),
 (3,'Ni2Ta','Ni2Ta',{'Ir':(0,5)},'approx_solubility'),
 (4,'Ta5Ir4Ni11','Ta5Ir4Ni11',{'Ir':(10,27),'Ni':(47,65),'Ta':(20,30)},'marginals'),
 (5,'mu_NiTa','NiTa',{},'Ni_deficient_label_only'),
 (6,'Ta8Ir5Ni7','Ta8Ir5Ni7',{},'ternary_nominal'),
 (7,'Ta5Ir8Ni7','Ta5Ir8Ni7',{},'ternary_nominal'),
 (8,'NiTa2','NiTa2',{},'Ta_rich_label_only'),
 (9,'sigma_IrTa3','IrTa3',{'Ni':(0,30)},'approx_solubility'),
 (10,'Ta15Ir3Ni2','Ta15Ir3Ni2',{'Ir':(15,20),'Ni':(7,20),'Ta':(65,70)},'marginals'),
 (11,'beta_Ir3Ta','Ir3Ta',{'Ni':(0,17)},'approx_solubility'),
 (12,'delta_IrTa','IrTa',{'Ni':(0,9)},'approx_solubility'),
 (13,'gamma_Ir3Ta2','Ir3Ta2',{'Ni':(0,8)},'approx_solubility'),
 (14,'(Ta)','Ta',{},'terminal'),
 (0,'zeta_Ni8Ta','Ni8Ta',{},'text_only_unmatched')]
assert np.allclose(frac('Ta15Ir3Ni2',s),frac('Ir0.6Ni0.4Ta3',s))
rows=[];pts=[];polygons=[];comparisons=[]
for i,phase,label,bounds,kind in entries:
    common=[s,900,1173.15,i,phase]
    flat=[n/100 if n is not None else '' for el in s.split('-') for n in bounds.get(el,(None,None))]
    rows.append([*common,label,kind,*flat,*src])
    if label:
        p=frac(label,s)
        role='nominal_check_only'
        if i in (4,6,7,10):
            role='same_as_w10_label'
            assert np.allclose(frac(base[i]['label'],s),p)
        if i==0:role='sensitivity_unmatched_only'
        pts.append([*common,label,*np.round(p,11),role,*src])
    if bounds:
        for k,(lo,hi) in bounds.items():
            a=100*float(base[i]['min'+k]);b=100*float(base[i]['max'+k])
            comparisons.append([i,phase,k,lo,hi,round(a,4),round(b,4),round(a-lo,4),round(b-hi,4)])
    if len(bounds)==3:
        # Polygon is an outer envelope conditional on treating approximate bounds as hard.
        # Vertices are calculated intersections of pairs of limits, not samples or measured tie-line ends.
        lower=np.array([bounds[el][0] for el in s.split('-')])
        upper=np.array([bounds[el][1] for el in s.split('-')])
        for pad in (0,1,2):
            u,v=lower-pad,upper+pad
            arr=set()
            for j,k in combinations(range(3),2):
                for p1,p2 in product((u[j],v[j]),(u[k],v[k])):
                    q=np.zeros(3,dtype=int)
                    q[j]=p1;q[k]=p2;q[3-j-k]=100-p1-p2
                    if np.all(q>=u) and np.all(q<=v):arr.add(tuple(q))
            a=np.array(sorted(arr))
            center=a.mean(axis=0)
            order=np.argsort(np.arctan2(a[:,1]-center[1],a[:,0]-center[0]))
            assert len(a)>=3
            for j,k in enumerate(order):
                polygons.append([*common,pad,j,*(a[k]/100),'outer_bound_not_measurement',*src])
cols='system T_C T_K w10_id phase'
source='source locator DOI URL sha256'
save('Ir_ranges.csv',cols+' formula status loIr hiIr loNi hiNi loTa hiTa '+source,rows)
save('Ir_points.csv',cols+' formula xIr xNi xTa status '+source,pts)
save('Ir_sensitivity.csv',cols+' pad_pp index xIr xNi xTa status '+source,polygons)
save('Ir_comparison.csv','w10_id phase element book_lo_atpct book_hi_atpct Li_lo_atpct Li_hi_atpct delta_lo_pp delta_hi_pp',comparisons)
print(len(rows),'labels;',len(pts),'formulas;',len(polygons),'diagnostic polygon vertices.')
print([x[3:10] for x in polygons if x[5]==0])
