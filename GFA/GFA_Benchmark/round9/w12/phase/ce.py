"""Read raw Figure 2 and check the tested compositions. Export scenario constraints only."""
from util import *
from PIL import Image
import pymupdf as pdf

def abstract(key):
    return data(key+'_o.json')['response']['results']['result'][0]['metadata']['oaf:entity']['oaf:result']['description']['$']
def doi(key):return data(key+'_c.json')['message']['DOI']
sys='Ce-Cu-Ga'
old={r['formula']:np.array([float(r['x'+str(j)]) for j in [1,2,3]]) for r in read('../../../round8/phase_points.csv') if r['system']==sys and r['branch']=='structural'}
for f,p in old.items():assert np.max(np.abs(frac(f,sys)-p))<1.e-10
# The acquired medium-resolution JPEG has two independent panels, each spanning x = 0-1.6.
# Recover markers by colour and segmented projection, before comparing with the visual read.
f='Ce14_2.jpg'
a=np.asarray(Image.open(d/f).convert('RGB'),float)
assert a.shape==(436,318,3)
r,g,b=a.transpose(2,0,1);v,u=np.indices(r.shape)
cols='panel index u_px v_px axis_lo_px axis_hi_px x_raw x_nominal deviation'
masks=[('a_green',np.minimum(g-r,g-b),(g-r>12)&(g-b>7)&(v>31)&(v<94)),('b_orange',np.minimum(r-g,r-b),(r-b>28)&(r-g>14)&(v>267)&(v<345))]
xs=[.2,.4,.5,.6,.8,1.,1.2,1.4]
pixels=[]
for label,W,M in masks:
    columns=np.where((M.sum(axis=0)>=2)&(np.arange(a.shape[1])>65)&(np.arange(a.shape[1])<258))[0]
    groups=np.split(columns,np.where(np.diff(columns)>3)[0]+1)
    assert len(groups)==8,groups
    for j,xx in enumerate(groups):
        z=M&np.isin(u,xx)
        px=np.average(u[z],weights=W[z]);py=np.average(v[z],weights=W[z])
        x=(px-61.5)/(265.5-61.5)*1.6
        assert abs(x-xs[j])<.013,(label,x,xs[j])
        pixels.append([label,j,round(px,4),round(py,4),61.5,265.5,round(x,6),xs[j],round(x-xs[j],6)])
save('Ce_fig2_read.csv',cols,pixels)
assert '0.2–1.4' in abstract('Ce14')
src=[doi('Ce14'),'P. Przybylski et al. 2014, Material and methods, Crystal structure, Fig.2a,b',
     'https://www.sciencedirect.com/science/article/abs/pii/S0022369714001590',url(f),sha(f)]
seg=[];main=[]
def digits(v):return ('%.8f'%v).rstrip('0').rstrip('.')
for j,x in enumerate(xs):
    name='CeCu'+digits(x)+'Ga'+digits(4-x)
    p=frac(name,sys)
    assert np.allclose(p,[.2,x/5,(4-x)/5])
    role='tested_sample_endpoint' if x in (.2,1.4) else 'tested_sample_internal'
    row=[sys,'BaAl4',j,*np.round(p,12),name,'CuCeGa3','Cu1.5CeGa2.5',800,1073.15,x,role,*src]
    main.append(row)
    if 'endpoint' in role:seg.append(row[:2]+[len(seg)]+row[3:])
fields='system phase index xCe xCu xGa formula replace_a replace_b T_C T_K x kind DOI locator URL figure figure_sha256'
save('Ce_segment.csv',fields,seg)
save('Ce_samples.csv',fields,main)
a,b=np.array([row[3:6] for row in seg])
for name in ('CuCeGa3','Cu1.5CeGa2.5'):
    t=(old[name][1]-a[1])/(b[1]-a[1])
    assert np.allclose((1-t)*a+t*b,old[name])
    assert (t>1)==(name=='Cu1.5CeGa2.5')
# Cho Table 4: use Cu and Ga independently. EDS 6.83 + 6.06 = 12.89, tabulated 12.90(11).
# Table 2: 8a occupied by Ce, 8b Cu 0.836(9), 96i mixed (Cu,Ga), Z=8.
# Only the sum is constrained by XRD. Cu:Ga inferred by the probe is a separate measurement.
ref='Cu6.80CeGa6.04'
assert ref in old
XRD8=(8*.836+96)/8
assert abs(XRD8-12.836)<1e-9
eds=np.array([6.83,6.06]);icp=np.array([6.15,6.29])
xrd_total=round(XRD8,2)
check=eds/eds.sum()*xrd_total
assert np.allclose(np.round(check,2),[6.80,6.04]) and np.allclose(eds.sum(),12.89)
assert np.allclose(icp.sum(),12.44)
source_ch='https://electronicsandbooks.com/edt/manual/Magazine/C/Chemistry%20of%20Materials/2009%20%20Volume%2021/Issue%2014%2C%20Pages%203027-3468/3072-3078.pdf#page=4'
raw=[]
for method,arr,rep,kind in [
    ('EDS',eds,'12.90(11)','composition_measurement'),
    ('ICP-OES',icp,'12.44','composition_measurement'),
    ('EDS_to_XRD',check,'12.84(1)','derived_reconstruction_check_only')]:
    form='CeCu'+digits(arr[0])+'Ga'+digits(arr[1])
    q=np.array([1.,*arr])/(1.+arr.sum())
    assert max(abs(frac(form,sys)-q))<1.e-8
    err=abs(q-old[ref])
    raw.append([sys,'NaZn13',method,ref,*np.round(q,12),form,*np.round(arr,10),round(arr.sum(),10),rep,round(100*sum(err),9),round(100*max(err),9),kind,doi('Cho09'),'J.Y. Cho et al. Chem. Mater. 2009, Table 2 and Table 4 (p.3075), indexed text only',source_ch])
save('Ce_methods.csv','system phase method replace_formula xCe xCu xGa formula Cu_over_Ce Ga_over_Ce sum_used sum_printed L1_pp max_abs_pp kind DOI locator URL',raw)
assert 'x=0.0, 0.2, 0.4, 0.6, 0.75 and 1.0' in abstract('Ce1993')
cu2=[]
for x in [0.,.2,.4,.6,.75,1.0]:
    f2='Ce'+('Cu'+digits(2-2*x) if x<1 else '')+('Ga'+digits(2*x) if x else '')
    p=frac(f2,sys)
    hit=[k for k,q in old.items() if np.max(abs(p-q))<1.e-8]
    cu2.append([sys,'CeCu2' if x<=.6 else 'AlB2',x,f2,*np.round(p,12),'|'.join(hit),'reported_sample_not_boundary',doi('Ce1993'),'Nakotte et al. IEEE Trans. Magn. 30 (1994), 1205–1207, abstract',url('Ce1993_o.json'),sha('Ce1993_o.json')])
assert sum(not row[7] for row in cu2)==2
save('Ce_Nakotte.csv','system prototype xGa_on_M formula xCe xCu xGa coincident kind DOI locator URL sha256',cu2)
print('Figure max error',max(abs(x[-1]) for x in pixels),'segment',a,b,'old',len(old))
print('Cho analysis',[(r[2],r[7],r[12]) for r in raw])
print('Nakotte',[(r[3],r[7]) for r in cu2])
