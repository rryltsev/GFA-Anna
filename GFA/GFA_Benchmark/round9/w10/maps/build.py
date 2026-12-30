"""Offline verification for w10. All writes are in the directory of this file."""
from pathlib import Path
from decimal import Decimal
import os,sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import csv,re,json,collections,itertools,hashlib,math,pymupdf as pm
from pathlib import Path
def read(path,sep=','):
 with Path(path).open('r',encoding='utf-8-sig',newline='',errors='replace')as f:return list(csv.DictReader(f,delimiter=sep))
def load(p):return json.loads((D/p).read_text('utf8'))
def pg(n):
 with pm.open(D/(n+'.pdf'))as z:
  return [' '.join(p.get_text().split())for p in z]
def hit(n,s,maxn=5,left=40,right=40):
 for i,p in enumerate(pg(n)):
  m=re.search(s,p,re.I)
  if not m:continue
  print(i+1,p[max(0,m.start()-left):m.end()+right])
  maxn-=1
  if not maxn:break

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def csvout(file,rows):
 with (D/file).open('w',encoding='utf-8-sig',newline='')as out:
  w=csv.DictWriter(out,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
def jsout(f,d):(D/f).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def chem(z):
 z=''.join(z.split())
 ls=re.findall(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)',z)
 if ''.join(k+n for k,n in ls)!=z:return ()
 return tuple(sorted((k,Decimal(n))for k,n in ls))
def system(z):return '-'.join(k for k,n in chem(z))
def total(z):return sum(n for k,n in chem(z))
downloads=[json.loads(s)for s in (D/'download.jsonl').read_text('utf8').splitlines()]
links={z['name']:z['url'] for z in downloads if z['status']=='ok'}
for z in downloads:
 if z['status']=='ok':assert sha(D/z['name'])==z['sha256'],z['name']
blocked=set(Path('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines())
strict=read('round8/observations.csv')
strict9=set(r['system'] for r in strict)
more=set(r['system'] for r in read('round8/light/excluded.csv'))
assert (len(blocked),len(strict),len(strict9))==(762,120,9)
assert more-blocked==strict9|{'Ag-P-Pt'}
day=read('round8/Резерв.csv',';')
nightfiles=[Path('round9/Резерв_01.csv')]+[Path(f'round9/w0{i}/Резерв_0{i}.csv') for i in range(2,10)]
night=[v for f in nightfiles for v in read(f,';')]
assert (len(day),len(night))==(29,63),(len(day),len(night))
priorfiles=[Path('round9/light/reserve.csv'),Path('round9/transition/reserve.csv')]+sorted(Path('round9').glob('w0[23456789]/*/reserve.csv'))
raw=[r for f in priorfiles for r in read(f)if r.get('formula')]
cohort=read('round9/catalog/leads.csv')
proxies=read('data/bulk.csv')
daykey={chem(v['Состав, ат.%'])for v in day}
nightkey={chem(v['Состав, ат.%'])for v in night}
rawkey={chem(v['formula'])for v in raw}
def overlap(f):
 k=chem(f);s=system(f)
 q1=[v['source']+' '+v['row']for v in cohort if v['system']==s and chem(v['formula'])==k]
 q2=[v['source']+' '+v['source_row']for v in proxies if v['system_bulk']==s and chem(v['formula'])==k]
 return dict(system=s,formula=f,masked762=int(s in blocked),strict9=int(s in strict9),old_ag_p_pt=int(s=='Ag-P-Pt'),n_day_system=sum(v['Система']==s for v in day),n_night_system=sum(v['Система']==s for v in night),old_day=int(k in daykey),old_night=int(k in nightkey),old_raw=int(k in rawkey),earlier_proxy='|'.join(q1+q2))
xu_doc=D.parent/'supp'/'4436_mmc1.docx'
assert sha(xu_doc)=='b407f6d27a0e8ec3cc5e59b1bb8166e6b40e96d0eebd92b45a08dd6b4f09c088'
from zipfile import ZipFile
import xml.etree.ElementTree as ET
with ZipFile(D.parent/'supp'/'4436_mmc1.docx')as z:
 t=ET.fromstring(z.read('word/document.xml'))
 ps=[''.join(y.text or '' for y in p.findall('.//{*}t'))for p in t.findall('.//{*}body/{*}p')]
 rows=[[''.join(y.text or '' for y in c.findall('.//{*}t'))for c in row.findall('./{*}tc')]for row in t.findall('.//{*}tbl')[0].findall('./{*}tr')]

assert rows[1][-3].strip()=='Dmax/mm'
assert any('10.1016/j.scriptamat.2014.06.002'in p for p in ps)
ref=[(i,a[0],float(a[-3]))for i,a in enumerate(rows,1)if a[-1]=='[117]']
assert len(ref)==13 and ref[0][0]==837 and ref[-1][0]==849
excerpts=read(D.parent/'supp'/'extracted.csv')
assert ref==[(int(v['row']),v['formula'],float(v['diameter']))for v in excerpts if v['index']=='4436' and v['ref']=='[117]']
sec={z['formula']:float(z['rod_mm_as_reviewed'])for z in read('round9/w03/light/secondary.csv')}
from PIL import Image,ImageDraw,ImageFont
import numpy as np
from scipy import ndimage as ndi
A=np.asarray(Image.open(D/'Laws_gr1_lrg.jpg')).astype(float)
red=(A[:,:,0]-A[:,:,1]>120)&(A[:,:,0]-A[:,:,2]>120)&(A[:,:,0]>160)
labs,nlabs=ndi.label(red,structure=np.ones((3,3)))
def comp(k):
 y,x=np.where(labs==k);return len(y),x.min(),x.max(),y.min(),y.max(),(x.max()+x.min())/2,(y.max()+y.min())/2,x.max()-x.min()+1,y.max()-y.min()+1
groups=[[k]if k not in (6,8)else [6,15,16]if k==6 else [7,8,14]for k in range(1,nlabs+1)if k not in(7,14,15,16)]
def band(k,ratio=.60):
 a,c=np.unique(k,return_counts=True);y=a[c>=ratio*c.max()]
 return (int(y.min())+int(y.max()))/2,(int(y.max())-int(y.min())+1)/2
def axes(g,r=.6):
 y,x=np.where(np.isin(labs,np.array(g)))
 a=x+y;b=x-y
 u,h=band(a,r);v,k=band(b,r)
 cx,cy=(u+v)/2,(u-v)/2
 hw=(h+k)/2
 l=max(max(abs(a-u)),max(abs(b-v)))+.5
 return cx,cy,hw,float(l),float(hw+l)

# 15 reference points from the grid itself, independent of all diameter labels.
ticks=np.array([(569.5,115,0,0),(478,274,5,0),(665,273,0,5),
(387,431,10,0),(574,430,5,5),(758,429,0,10),
(299,592,15,0),(854,589,0,15),(209,749,20,0),(950,747,0,20),
(116,907,25,0),(301,906,20,5),(486,905,15,10),(857,904,5,20),(1042,904,0,25)],float)
P=np.column_stack((ticks[:,2:],np.ones(len(ticks))))
M=np.linalg.lstsq(P,ticks[:,:2],rcond=None)[0]
I=np.linalg.inv(np.column_stack((M,[0,0,1])))
M3=np.linalg.solve(P[[0,10,-1]],ticks[[0,10,-1],:2])
I3=np.linalg.inv(np.column_stack((M3,[0,0,1])))
def xyp(f):
 n=dict(chem(f))
 return np.array([float(n['Ni']),float(n['Ca']),1])@M
def est(x,y,m=I):
 ni,ca,v=np.array([x,y,1])@m
 return np.array([100-ni-ca,ni,ca])
def xystr(a):return ','.join('%.3f'%v for v in a)
csvout('grid.csv',[dict(x=x,y=y,Ni=ni,Ca=ca,offset_px=round(np.linalg.norm(p-[x,y]),3))for (x,y,ni,ca),p in zip(ticks,P@M)])
jsout('grid.json',dict(method='[Ni,Ca,1] @ M is [x,y] in original 1181 x 1000. M3 uses only outer corners.',M=M.tolist(),M3=M3.tolist(),rms_radial_px=round(np.sqrt(np.mean(np.sum((P@M-ticks[:,:2])**2,1))),3),max_radial_px=round(np.max(np.linalg.norm(P@M-ticks[:,:2],axis=1)),3)))
assert nlabs==23 and len(groups)==19
components=[dict(id=i,pixels=n,x_min=l,x_max=r,y_min=t,y_max=b,center_x=(l+r)/2,center_y=(t+b)/2,marker=next(k for k,g in enumerate(groups,1)if i in g))for i in range(1,24)for n,l,r,t,b,*_ in [comp(i)]]
csvout('components.csv',components)
markers=[]
for j,g in enumerate(groups,1):
 cx,cy,hw,l,extent=axes(g)
 xyr=np.asarray([axes(g,r)for r in [.52,.60,.68]])
 mr=est(cx,cy)
 markers.append(dict(id=j,components='+'.join(map(str,g)),x=cx,y=cy,red_span_estimate=extent,
    half_width_diagonal=hw,half_length_diagonal=l,span_low=xyr[:,4].min(),span_high=xyr[:,4].max(),
    center_variation=round(np.max(np.linalg.norm(xyr[:,:2]-xyr[1,:2],axis=1)),3),
    Mg_at_est=round(mr[0],3),Ni_at_est=round(mr[1],3),Ca_at_est=round(mr[2],3),
    max_grid_delta_at=round(abs(mr-est(cx,cy,I3)).max(),3),confirmed_formula='',Dmax=''))
csvout('markers.csv',markers)
center=np.array([[z['x'],z['y']]for z in markers])
reader2=[(468,554.5,58),(509.5,554.5,60),(542,554.5,60),(511,576,74),(505,619,49),(542,620,58)]
reader=[]
for x,y,w in reader2:
 k=int(np.argmin(np.linalg.norm(center-[x,y],axis=1)));z=markers[k]
 reader.append(dict(id=k+1,reader_2_x=x,reader_2_y=y,reader_2_outer_span=w,red_x=z['x'],red_y=z['y'],red_span=z['red_span_estimate'],diff_center_px=round(math.hypot(x-z['x'],y-z['y']),3),diff_span_px=w-z['red_span_estimate']))
csvout('reader_check.csv',reader)
assert len(set(z['id']for z in reader))==6
fig2={'Mg88Ni7Ca5':1,'Mg86Ni8Ca6':2,'Mg86Ni9Ca5':3,'Mg85.35Ni9.09Ca5.56':4,'Mg88Ni5Ca7':5,'Mg86Ni5Ca9':6,'Mg85Ni5Ca10':7}
fig3={'Mg85.35Ni9.09Ca5.56':'a,b','Mg86Ni10Ca4':'c','Mg85Ni5Ca10':'d'}
cross=[]
for n,f,d in ref:
 xy=xyp(f)
 delta=np.linalg.norm(center-xy,axis=1); k=int(np.argmin(delta));m=markers[k]
 accept=delta[k]<=12
 secv=sec.get(f,'')
 cross.append(dict(row=n,formula=f,label_S1_mm=d,x_pred=round(xy[0],2),y_pred=round(xy[1],2),
            nearest_id=k+1,nearest_px=round(delta[k],2),runner_up_px=round(sorted(delta)[1],2),
            match_id=k+1 if accept else '',red_span=m['red_span_estimate'] if accept else '',
            fig2_trace=fig2.get(f,''),fig3_panel=fig3.get(f,''),fig4b_rod_mm=1.2 if n==841 else '',
            Jilani_T2_12_mm=secv,check_Zc_minus_0p7_s_mm=round(d-.7*secv,3)if secv else '',Dmax=''))
csvout('crossref.csv',cross)
assert len({z['match_id']for z in cross if z['match_id']})==12
assert [z['row']for z in cross if not z['match_id']]==[840]
assert all(abs(z['check_Zc_minus_0p7_s_mm'])<=.03001 for z in cross if z['Jilani_T2_12_mm'])
# Geometric comparison only. No inference of critical diameter or conversion to rod data.
# Local raw crop and manual ids. Outer coordinates stay fixed under the raw-image overlay.
img=Image.open(D/'Laws_gr1_lrg.jpg').convert('RGB')
zoom=4
canvas=img.crop((405,400,720,770)).resize((315*zoom,370*zoom),Image.Resampling.BICUBIC)
draw=ImageDraw.Draw(canvas)
font=ImageFont.truetype('arialbd.ttf',23)
for z in markers:
 x=(z['x']-405+.5)*zoom;y=(z['y']-400+.5)*zoom
 draw.ellipse((x-19,y-19,x+19,y+19),fill='#043D57',outline='#FCFFFF',width=2)
 draw.text((x,y),str(z['id']),font=font,fill='white',anchor='mm')
for z in cross:
 x=(z['x_pred']-405+.5)*zoom;y=(z['y_pred']-400+.5)*zoom
 draw.rectangle((x-7,y-7,x+7,y+7),fill='#FFC900',outline='#171E28',width=2)
 if not z['match_id']:draw.text((x+10,y+7),'S1 840',font=font,fill='#192B40',stroke_width=3,stroke_fill='white',anchor='lm')
for z in markers:
 x=(z['x']-405+.5)*zoom;y=(z['y']-400+.5)*zoom
 draw.text((x,y),str(z['id']),font=font,fill='white',anchor='mm',stroke_width=1,stroke_fill='#043D57')
canvas.save(D/'Laws_index.png')
# A calibration of x on the *wedge* micrograph only.
ax=np.array([(137.5,1.2),(298.5,1.1),(463.5,1.),(629.5,.9),(799.5,.8),(957,.7),(1121.5,.6),(1292.5,.5)])
slope,intercept=np.polyfit(ax[:,0],ax[:,1],1)
img3=np.asarray(Image.open(D/'Laws_gr3_lrg.jpg').convert('L'),dtype=float)
def texture(c,a,b):
 # Horizontal bins. Exclude panel letters, scale bars, legend and arrow.
 v=img3[a:b,max(0,c-14):c+15]
 return np.std(v-ndi.gaussian_filter(v,3))
trows=[dict(x_center=x,wedge_axis_mm=round(slope*x+intercept,3),b_texture=round(texture(x,560,620),2),c_texture=round(texture(x,850,919),2),d_texture=round(texture(x,1160,1226),2)) for x in range(105,1356,10)]
csvout('wedge_axis.csv',trows)
wcheck=[]
for v in cross:
 if not v['fig3_panel']:continue
 x=(v['label_S1_mm']-intercept)/slope
 wcheck.append(dict(row=v['row'],panel=v['fig3_panel'],S1_label=v['label_S1_mm'],x_if_wedge=round(x,1),in_image=int(0<=x<img3.shape[1]),axis_only='diagnostic',critical_diameter=''))
csvout('wedge_check.csv',wcheck)

# Cu-Zr-S. Infer the marker centres from the actual image, preserving x labels and the nonzero lower axis.
pix=np.asarray(Image.open(D/'Sul_gr3_lrg.jpg')).astype(int)
sq=(pix.max(2)-pix.min(2)<8)&(pix[:,:,0]<88)&(pix[:,:,0]>21)
labels,n=ndi.label(sq,structure=np.ones((3,3)))
dots=[]
for k,v in enumerate(ndi.find_objects(labels),1):
 r,c=v
 if not(30<=r.stop-r.start<=42 and 30<=c.stop-c.start<=42 and np.sum(labels[v]==k)>950):continue
 x,y=(c.start+c.stop-1)/2,(r.start+r.stop-1)/2
 if 845<x<890 and 790<y<850:continue # legend
 dots.append((x,y))
dots.sort()
sxs=[0,.5,1,1.5,2,2.5,3,4]
assert len(dots)==len(sxs)
def formula(x,el='S'):
 f=50-x/2
 return f'Cu{f:g}Zr{f:g}'+(f'{el}{x:g}'if x else '')
ds=[]
for (x,y),s in zip(dots,sxs):
 s_graph=(x-330.5)*4/(1285.5-330.5)
 assert abs(s_graph-s)<.01
 er=1.2-(y-32.5)*1.1/(1174.5-32.5)
 ds.append(dict(formula=formula(s),x_S_at=s,x_px=x,y_px=y,x_graph_at=round(s_graph,4),DSC_ratio_graph=round(er,3),px_3_vertical_error=round(3*1.1/1142,4),DSC_fig2b_mm=2,XRD_fig1b_mm=2 if s in (0,1,2,3,4)else '',XRD_fig1c_mm=3 if s in (1,2,3) else '',Dmax='',use='binary' if not s else 'prior w03 sample' if s%1==0 else 'sample only'))
csvout('DSC_S.csv',ds)
# Narrow feature in the orange 1 at.% S XRD curve. Local pixel heights are not phase fractions.
z=np.asarray(Image.open(D/'Sul_gr1_lrg.jpg')).astype(float)[482:605,1159:1159+920]
orig=np.asarray(Image.open(D/'Sul_gr1_S.png')).astype(float)
assert orig.shape[1]>=920
mask=(z[:,:,0]-z[:,:,2]>90)&(z[:,:,1]-z[:,:,2]>35)&(z[:,:,0]>165)
trace=[]
for x in range(271,314):
 y=np.where(mask[:,x])[0]+482
 if not len(y):continue
 trace.append(dict(x_crop=x,x_native=x+1159,y_top=min(y),y_median=np.median(y),y_bottom=max(y)))
def med(l,r):return np.median([z['y_median']for z in trace if l<=z['x_crop']<=r])
height=.5*(med(285,291)+med(301,307))-med(295,296)
assert 12<height<24
csvout('S1_trace.csv',trace)
rows=[]
for r in ds:
 x=r['x_S_at'];f=r['formula']
 if x not in (.5,1.5,2.5):continue
 ck=overlap(f)
 assert total(f)==100 and system(f)=='Cu-S-Zr'
 assert all(ck[k]==0 for k in ['masked762','strict9','old_ag_p_pt','n_day_system','old_day','old_night','old_raw'])
 assert not ck['earlier_proxy']
 n=int(x*2)+1
 rows.append(dict(system=system(f),formula=f,kind='sample',Dmm=2,url=links['Sul_gr2_lrg.jpg'],
    locator=f'Jiang et al., Acta Mater. 255 (2023) 119064, DOI 10.1016/j.actamat.2023.119064, §Sample preparation, Fig. 2b row {n} (S{x:.1f}), Fig. 3 black square at x={x} at.% S, cf. Fig. 1b.',
    note='Дуговая плавка Cu, Zr и Cu₂S в аргоне с титановым геттером, не менее пяти переплавок. Цилиндр Ø2 мм по методике и кривой ДСК при 20 К/мин. Рис. 3 подтверждает сравнение с пластиной 0,5 мм. РСА этого состава на рис. 1 нет. Аморфность всего цилиндра и максимум не установлены. Форма для литья и способ охлаждения не указаны в открытом фрагменте.',
    protocol='Jiang2023_rods_DSC',asset='Sul_gr2_lrg.jpg',earlier_proxy=ck['earlier_proxy']))
assert list(rows[0])==list(read('round9/w09/rare/reserve.csv')[0])
csvout('reserve.csv',rows)
se_old=read('round9/transition/reserve.csv')
se5=[v for v in se_old if v['system']=='Cu-Se-Zr']
collision=sorted(set([z['formula']for z in cross]+list(fig2)+[formula(x)for x in sxs if x]+[v['formula']for v in se5]))
csvout('overlap.csv',[overlap(f) for f in collision])
assert all(z['formula']in collision for z in rows)

from PIL import Image,ImageDraw
import numpy as np
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
prior_dir=Path('round9/w08/cu')
imgs={'W15':Image.open(prior_dir/'Wu15_Fig2.jpg').convert('RGB'),
      'W16':Image.open(D/'Wu_gr2_lrg.jpg').convert('RGB'),
      'CN':Image.open(prior_dir/'CN105401104A_6.png').convert('RGB')}
boxes={'W15a':(0,0,452,340),'W15b':(459,0,908,340),'W15c':(916,0,1366,340),
 'W15d':(0,347,452,681),'W15e':(459,347,908,681),'W15f':(916,347,1366,681),
 'W15g':(232,691,682,1031),'W15h':(691,691,1141,1031),
 'W16a':(3,4,1374,1032),'W16b':(1386,4,2758,1032),
 'W16c':(3,1040,1374,2067),'W16d':(1386,1040,2758,2067),'CN1':(136,74,530,369)}
normalized={}
yy,xx=np.ogrid[:330,:440];core=((yy-165.)**2+(xx-220.)**2<142**2)&(yy<280)
for key,box in boxes.items():
 rgb=imgs[key[:3] if key.startswith('W')else'CN'].crop(box).resize((440,330),Image.Resampling.LANCZOS)
 a=np.asarray(rgb).astype(float)
 r,g,b=a.transpose(2,0,1)
 z=np.asarray(rgb.convert('L')).astype(float)
 ban=((r>130)&(r-g>90)&(g<85))|((b>100)&(b-r>18))|(g>235)
 mask=core & ~ndi.binary_dilation(ban,iterations=4)
 if key=='CN1':mask[220:267,120:340]=False
 if key=='W15d':mask[0:94,277:]=False
 if key=='W15d':
  u=xx*.75+yy
  mask[(u>294)&(u<348)&(xx>150)&(xx<310)]=False
 delta=ndi.gaussian_filter(z,1.15)-ndi.gaussian_filter(z,4.0)
 normalized[key]=(mask.astype(float),delta,rgb)
def ncc(a,b):
 m,z,_=normalized[a]
 orig_m=m.copy();m=m*((yy-165.)**2+(xx-220.)**2>70.**2)
 n,w,_=normalized[b]
 # Fit only a small x/y translation. Preserve scale as determined by panel dimensions.
 def corr(x,y):return fftconvolve(x,y[::-1,::-1],mode='full')[329-48:329+49,439-48:439+49]
 area=corr(m,n)
 av=corr(m*z,n)/area;bv=corr(m,n*w)/area
 sd1=np.sqrt(np.maximum(1e-6,corr(m*z*z,n)/area-av*av));sd2=np.sqrt(np.maximum(1e-6,corr(m,n*w*w)/area-bv*bv))
 C=(corr(m*z,n*w)/area-av*bv)/sd1/sd2
 p=np.unravel_index(C.argmax(),C.shape)
 iy,ix=(int(i)-48 for i in p)
 # Reserve a radius-52 core, with an 18 px guard, as independent verification of the same displacement.
 nz=np.roll(n,(iy,ix),(0,1));wz=np.roll(w,(iy,ix),(0,1))
 submask=(orig_m*nz>0)&((yy-165.)**2+(xx-220.)**2<52.**2)
 cut=np.corrcoef(z[submask],wz[submask])[0,1]
 return dict(A=a,B=b,dx=ix,dy=iy,pixels=int(round(area[p])),corr=round(float(C[p]),4),trim_corr=round(float(cut),4),trim_area=int(submask.sum()))

matches=[ncc(a,b)for a in ('W16a','W16b','W16c','W16d')for b in [*('W15'+x for x in 'abcdefgh'),'CN1']]
csvout('Wu_registration.csv',matches)
jsout('Wu_settings.json',dict(boxes=boxes,resized=[440,330],fit='masked annulus centered on A, r=70..142 px, y<280, translations +/- 48 px',check='masked disk on A, r<52 px, same translation as annulus',older_image_sha={f:sha(prior_dir/f)for f in ('Wu15_Fig2.jpg','CN105401104A_6.png')}))
best=[max([z for z in matches if z['A']==a and z['B']!='CN1'],key=lambda z:z['corr'])for a in ('W16a','W16b','W16c','W16d')]
assert [z['B']for z in best]==['W15a','W15d','W15f','W15h']
# Unmodified selected crops after the fitted translation. Keep originals for independent inspection.
out=Image.new('RGB',(4*282,2*323),'#FFFFFF');draw=ImageDraw.Draw(out)
for j,m in enumerate(best):
 for i,t in enumerate(['A','B']):
  key=m[t];x=220-m['dx']*i;y=165-m['dy']*i
  out.paste(normalized[key][2].crop((x-141,y-141,x+141,y+141)),(j*282,323*i+37))
  draw.text((j*282+12,323*i+4),key.replace('W','Wu 20')[:-1]+'   Fig. 2'+key[-1],font=font,fill='#043D57')
out.save(D/'Wu_aligned.png')
csvout('Wu_best.csv',best)

from decimal import Decimal
baj=read(D/'Baj_raw.csv')
dcols=list(baj[0])[:-1]
btri=[]
for i,r in enumerate(baj,2):
 e=[k for k in dcols if Decimal(r[k])>0]
 if len(e)!=3:continue
 s='-'.join(sorted(e));q=sum(Decimal(r[k])for k in e)
 f=''.join(k+format(Decimal(r[k])*100,'f').rstrip('0').rstrip('.') if '.'in format(Decimal(r[k])*100,'f')else k+str(Decimal(r[k])*100)for k in e)
 btri.append(dict(row=i,system=s,formula=f,total_percent=str(q*100),label=r['Dmax_mm'],masked762=int(s in blocked),has_nominal_total=int(abs(q-1)<Decimal('1e-6'))))

rd=read('round9/catalog/r11_Alloys_Dataset_Supplementary_filesA_.csv')
def match_key(v,c,s):
 q=tuple(sorted((k,Decimal(v[k])) for k in c if v[k]and Decimal(v[k])!=0))
 return q,Decimal(v[s])
r11={match_key(v,list(rd[0])[2:-1],'Dmax')for v in rd}
matches11={i for i,v in enumerate(baj,2)if match_key(v,dcols,'Dmax_mm')in r11}
for v in btri:
 v['R11_exact_all']=int(v['row']in matches11)
 v['R9_catalog_equal']=','.join(x['source']+'#'+x['row']for x in cohort if x['system']==v['system']and chem(x['formula'])==chem(v['formula'])and Decimal(x['label_mm'])==Decimal(v['label']))
 v['round8_observed']='|'.join(z['Dmm'] for z in strict if v['system']==z['system'] and chem(z['formula'])==chem(v['formula']))
 v['prior_night']=int(chem(v['formula']) in nightkey)
csvout('Baj_ternary.csv',btri)
reviewb=[v for v in btri if not v['masked762']]
assert len(reviewb)==8
csvout('Baj_review.csv',reviewb)

def norm10(s):
 s=s.replace('ﬁ','fi').replace('ﬀ','ff')
 s=re.sub('<[^>]*>',' ',s)
 return ' '.join(s.split())
def datsingle(v):
 r=v['attributes']
 return dict(doi=r['doi'],type=r['types']['resourceTypeGeneral'],title=norm10(r['titles'][0]['title']),year=r['publicationYear'],url=r['url'],abstract=' '.join(norm10(z['description'])for z in r.get('descriptions',[])if z.get('descriptionType')=='Abstract')[:8000])
dm={}
for f in sorted(D.glob('Data*.json')):
 for i,v in enumerate(load(f.name)['data']):
  d=datsingle(v)
  if d['doi']not in dm:dm[d['doi']]=dict(**d,batch=f.name,idx=i)
def pselect(q='',mx=99,cl=95):
 c=0
 for n,v in enumerate(dm.values()):
  if re.search(q,v['title'],re.I):
   print(n,v['doi'],v['title'][:cl]);c+=1
   if c>=mx:break

csvout('datacite.csv',[{k:z[k] for k in ['doi','type','title','year','url','batch','idx']} for z in dm.values()])
assert len(dm)==139
ql=load('search.json')
csvout('queries.csv',[dict(group=i,query=x,hits_in_group=len(z['hits']))for i,z in enumerate(ql,1)for x in z['q']])
csvout('downloads.csv',[{k:v.get(k,'')for k in ['name','url','date','status','size','sha256','final_url']}for v in downloads])
paper_notes={
 'Liu1998':[(33,'с. 18, §2.2. Переплав в кварцевой трубке и впрыск аргоном в медную форму для плоских полосок. Типичная толщина 1 мм. РСА Co Kα.'),
 (36,'с. 21, рис. 2.2. РСА Mg65−xLixCu25Y10 при x=0,3,6,8,10,15. Полоски толщиной 1 мм. Только x=0 тройной, Cu–Mg–Y под маской.')],
 'eth':[(95,'с. 76. Две тройные основы с 12 ат.% Al. Исследовано влияние атмосферы с водородом.'),(98,'с. 79. Для Zr64Cu24Al12 и Zr66Cu22Al12 указаны 5,1 и 2,8 мм в Ar, 6,8 и 4,9 мм при 5% водорода. Два состава и разные условия.')],
 'Luo19':[(2,'с. 217, §2.1–2.2. Всасывание в водоохлаждаемую медную форму. Zr64Cu24Al12 в стержнях 3 мм, Zr55Cu30Al10Ni5 в пластинах. РСА Cu Kα. Исследована обработка водородом.')],
 'ar2011':[(137,'Project A4. Упомянуты стеклообразующие сплавы Mg–Ca для имплантатов. На рис. 2 микроструктура композита с оксидом иттрия.')],
 'ar2013':[(43,'Project A4. Упомянуты исследования структуры и завершённые диссертации. Диаметров стержней на странице нет.')],
 'ar2014':[(62,'Средняя колонка, список публикаций. Подтверждена библиография Laws и соавт., Scripta Mater. 88, 37–40, 2014.')]}
orig_notes={
 'Laws':['Рис. 1. Нет численной шкалы размеров красных крестов. Позиции вынесены в markers.csv.','Рис. 2. Семь кривых с указанием состава, без диаметра.','Рис. 3a. РСА Mg85.35Ni9.09Ca5.56 при Ø1 мм. Панели b–d снабжены шкалой толщины клина.','Рис. 4b. Данные при сжатии инжекционных стержней 1,2 мм.'],
 'Sul':['Рис. 1b,c. 2 мм при x=1,2,3,4. 3 мм при x=1,2,3. Дифракционные пики кристаллической фазы.','Рис. 2b. ДСК при 20 К/мин, 2 мм для восьми составов с учётом базы, включая 0,5, 1,5 и 2,5 ат.% S.','Рис. 3. Отношение энтальпий и восемь квадратных символов. См. DSC_S.csv.'],
 'Se':['Рис. 1b,c. У Se3 при 1 мм видны три серых ромба и плечо. При 2 мм есть пики.','Рис. 2. Микроскопия, локальная ЭД и карты Cu, Zr, Se, O. Диаметр конкретного образца на панели не указан.','Рис. 3. Высокоразрешающая микроскопия. Подписи диаметра нет.','Рис. 4c. Se3 при 1 мм маркирован аморфным, при 2 мм кристаллическим.'],
 'Jil':['Рис. 1. Легенда маркеров для других двух систем. Калибровка для рис. 1 Laws из этой легенды не следует.'],
 'Wu':['Рис. 1. Точки с Zn из другой геометрии.','Рис. 2. Панель c подписана Cu46.25Zr46.25Zn7.5. Сопоставление с Wu 2015 в Wu_registration.csv.']}
docs=[];blocks=[]
for k,entries in paper_notes.items():
 p=D/(k+'.pdf')
 with pm.open(p)as doc:
  seen=[n for n,t in entries]
  docs.append(dict(name=p.name,url=links[p.name],sha256=sha(p),pages=len(doc),requested=seen,reviewed=seen,gaps=[],method='builtin_vlm',scope='Selected pages. Images inspected locally.'))
  for n,t in entries:
   a=f'{k}_{n}.jpg'
   assert n<=len(doc)and (D/a).is_file()
   blocks.append(dict(id=f'{k}-{n}',document=p.name,page=n,order=1,type='mixed',content=t,asset=a))
for k,contents in orig_notes.items():
 for i,caption in enumerate(contents,1):
  a=f'{k}_gr{i}_lrg.jpg'
  with Image.open(D/a)as im:
   docs.append(dict(name=a,url=links[a],sha256=sha(D/a),size=im.size,figure=i,method='builtin_vlm',gaps=[]))
  blocks.append(dict(id=f'{k}-F{i}',document=a,page=None,order=i,type='figure',content=caption,asset=a))
(D/'blocks.jsonl').write_text(''.join(json.dumps(b,ensure_ascii=False)+'\n'for b in blocks),encoding='utf8')
(D/'document.md').write_text('# Выборочная визуальная сверка\n\n'+'\n'.join(f"## {b['id']}\n\n[{b['document']}]({b['asset']})\n\n{b['content']}\n"for b in blocks),encoding='utf8')
jsout('extraction.json',dict(summary='Targeted evidence, local VLM with PDF text and image guides, no cloud OCR. Not a full transcription.',documents=docs,block_count=len(blocks)))
report=dict(mask762=len(blocked),strict9=len(strict9),strict_rows=len(strict),r8_reserve=len(day),r9_w01_09_reserve=len(night),new_sample=len(rows),new_bounded=0,new_Dmax=0,eligible_series=0,
    mg_red_components=nlabs,mg_crosses=len(markers),xu_labels=len(ref),matched_xu=sum(bool(z['match_id'])for z in cross),unmatched_xu=[v['row']for v in cross if not v['match_id']],trace_S1_dy_px=float(height),
    query_groups=len(ql),queries=sum(len(z['q'])for z in ql),datacite_dois=len(dm),bajpai_dataset_rows=len(baj),bajpai_ternaries=len(btri),bajpai_valid_sum=sum(z['has_nominal_total']for z in btri),bajpai_ternary_systems=len({z['system']for z in btri}),bajpai_nonmasked=len(reviewb),bajpai_repeat_R11=len(matches11),Baj_All8_catalog_match=all(z['R9_catalog_equal']for z in reviewb),Wu_pairs=len(matches),downloads=len(links),requests=len(downloads),pdf_documents=len(paper_notes))
jsout('audit.json',report)
print(report)

