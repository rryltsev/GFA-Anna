"""Data behind the 1070 K isotherm, 0-67 at.% P. All calculations on local files only."""
from support import *
from PIL import Image

s='Ni-P-Ta'
f='TaP_large1.jpg'
article='https://www.sciencedirect.com/science/article/abs/pii/S0925838820344856'
fig1='https://ars.els-cdn.com/content/image/1-s2.0-S0925838820344856-gr1_lrg.jpg'
fig3=fig1.replace('gr1_','gr3_')
eis='https://physics.lnu.edu.ua/wp-content/uploads/Abstracts_Book_eISPCS-20.pdf#page=42'
doi='https://doi.org/10.1016/j.jallcom.2020.158122'
A=np.asarray(Image.open(d/f).convert('L'))
assert A.shape==(1176,2167)
# Coordinate system used for readings on the binary edge only.
xL,xR=52,1738
y=1065
def coor(x):
    return 100*(x-xL)/(xR-xL)
def mark(x,y,window=4):
    # centre of connected dark segment, nearest target. Exclude ticks by using y=1065.
    row=A[y]
    runs=np.flatnonzero(np.diff((row<125).astype(int),prepend=0,append=0)).reshape(-1,2)
    c=[(l+r-1)/2 for l,r in runs if abs((l+r-1)/2-x)<window]
    assert len(c)==1,(x,y,c)
    return float(c[0])
edge={'(Ta)':(52,95),'Ta2Ni':(550,609),'TaNi':(827,892),'TaNi2':(1143,1195),'TaNi3':(1302,1348),'(Ni)':(1679,1738)}
limits={}
linecheck=[]
for phase,values in edge.items():
    Z=[]
    for i,x in enumerate(values):
        if x in (xL,xR):
            xx=x
            mode='axis vertex'
            raw=''
        elif phase=='Ta2Ni':
            # White band without gray shading: track both printed rays down to the baseline to diagnose only.
            mode='white interval, not a measured boundary'
            Y=np.arange(1043,1068)
            X=[mark(int(round(x-(1073-h)*(.42 if i==0 else .56))),h,5) for h in Y]
            xx=float(np.polyval(np.polyfit(Y,X,1),1073))
            raw=mark(547 if i==0 else 604,1065)
        else:
            mode='project gray edge to P=0'
            xx=raw=mark(x,y)
        Z.append(coor(xx))
        linecheck.append([phase,i,mode,raw,round(xx,3),round(coor(xx),5),f])
    limits[phase]=Z
    print(phase,'xNi (%)',np.round(Z,4))
save('ta_edge.csv','phase index treatment x_at_y1065_px projected_x_px Ni_atpct source',linecheck)

def binary(phase):
    a=[]
    for v in limits[phase]:
        if v<1e-9:a.append('Ta')
        elif v>100-1e-9:a.append('Ni')
        else:a.append(f'Ni{v:.6f}Ta{100-v:.6f}')
    return a
def entry(phase,formula,kind='text',source='TaP_21_o.json',loc='Abstract',url=doi):
    return (1070,phase,formula,kind,source,loc,url)
def graph(phase):
    assert phase!='Ta2Ni'
    return entry(phase,binary(phase),'graph_edge',f,'Fig.1 Ta-Ni base. Binary projection of gray shading, approx.',fig1)
groups=[graph('(Ta)'),
    entry('Ta2Ni','Ta2.1Ni0.9 Ta2Ni','text_binary_limits','TaP_21_c.json','Isothermal section, first paragraph. Formula range in publisher snippet, file is metadata only.',article),
    entry('TaNi','Ta7.15Ni5.85 Ta6.74Ni6.27','text_binary_limits','TaP_21_c.json','Isothermal section, first paragraph. Formula range in publisher snippet, file is metadata only.',article),
    graph('TaNi2'),graph('TaNi3'),graph('(Ni)'),
    entry('Ta3P','Ta3P Ta2.8Ni0.2P','solid_solution'),
    entry('Ta2P','Ta2P','label',f,'Fig.1, Ta-P edge',fig1),
    entry('Ta5P3','Ta5P3','label',f,'Fig.1, Ta-P edge',fig1),
    entry('TaP','TaP Ta0.82Ni0.18P','solid_solution'),
    entry('Ni3P','Ni3P Ni2.8Ta0.2P','solid_solution'),
    entry('LT-Ni5P2','Ni5P2','label',f,'Fig.1 and Isothermal section, LT polymorph',fig1),
    entry('Ni12P5','Ni12P5','label',f,'Fig.1 and Isothermal section',fig1),
    entry('Ni2P','Ni2P Ni1.75Ta0.25P','solid_solution'),
    entry('Ni5P4','Ni5P4','label',f,'Fig.1 and Isothermal section',fig1),
    entry('NiP2','NiP2','label',f,'Fig.1 and Isothermal section. Only a label, narrow binary range not quantified.',fig1),
    entry('Ta4NiP','Ta4NiP','ternary_label','TaP_21_o.json','Abstract, Fig.1 number 1'),
    entry('TaNi2P','TaNi2P','ternary_nominal','TaP_21_o.json','Abstract, Fig.1 number 2. See separate refined option.'),
    entry('Ta5Ni4P4','Ta5Ni4P4 Ta4.81Ni4.19P4','ternary_range','TaP_21_o.json','Abstract, Fig.1 number 3. Refined 4.811(9) / 4.189(9).'),
    entry('TaNiP','Ta1.10Ni0.90P Ta0.82Ni1.18P','ternary_range','TaP_large3.jpg','Fig.3 labels and abstract. Fig.1 number 4.',fig3),
    entry('TaNiP2','TaNiP2','ternary_label','TaP_21_o.json','Abstract, Fig.1 number 5'),
    entry('Ta0.92Ni0.08P2','Ta0.92Ni0.08P2','ternary_refined',f,'Fig.1 number 6, u(Ni)=0.01 in formula. Independent label on eis20.pdf p.40.',fig1)]
assert len(groups)==22
make(s,groups)
# These replace the WHOLE group if used. Do not append as extra phases.
swap=[
    entry('TaNi2P','Ta0.95Ni2.05P','refined_2020','eis20.pdf','PDF p.42, print p.40, u(Ni)=u(Ta)=0.02 in formula. Same unit cell as article.',eis),
    entry('Ta5Ni4P4','Ta5Ni4P4 Ta4.811Ni4.189P4','refined_2020','eis20.pdf','PDF p.42, print p.40, single crystal. Same precision as article, no extra phase.',eis),
    graph('TaNi')]
make(s,swap,'Ni-P-Ta_options.csv')
# Check all numeric fields against the local abstract.
src=(d/'TaP_21_o.json').read_text(encoding='utf-8')
for item in ['Ta1.10','0.82Ni0.90','1.18P','Ta5.00','4.81Ni4.00','4.19P4','Ta4.811','(9)Ni4.189','TaNi2P','TaNiP2','0.18','0.25','0.2']:
    assert item in src,item
print('Checked abstract keywords and Fig.1 raster.')
