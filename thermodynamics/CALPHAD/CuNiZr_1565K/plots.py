import numpy as np, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt,matplotlib.tri as mt,matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,Patch
from matplotlib.collections import LineCollection
from collect import *
H=np.sqrt(3)/2
navy='#15374d';ink='#253c50';teal='#077568';orange='#be5115';red='#b1253c';muted='#536779';blue='#405fbc'
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':ink,'axes.edgecolor':navy,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,'font.size':10,'lines.solid_capstyle':'round'})
def xy(a,n):return np.asarray(n)+.5*np.asarray(a),H*np.asarray(a)
def ij(r):return xy(float(r['xCu']),float(r['xNi']))
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components,dijkstra
from collections import defaultdict,Counter
light='#d5efeb';tan='#f7d7ab';mid='#d0a574';gray='#c1cbd8';violet='#7652a6'
spec={'L':(navy,'o',23,'41   жидкость'),'M':('#b35113','s',27,'37   переохлаждение¹'),'D':(violet,'^',36,'17   две жидкости¹'),'U':('#b31e42','D',35,'20   внутри спинодали¹'),'E':('#e39b11','P',80,'4     у границы')}
def mesh(T=1565):
 g=np.load(out/f'grid_A_{T}.npz')
 a,n=g['CU'],g['NI'];p=g['phase'];f=np.nan_to_num(g['amount']);v=g['xphase']
 xx,yy=xy(a,n);fl=(f*(p=='LIQUID')).sum(1)
 pairs=defaultdict(list);trips={};names=Counter();ties=[]
 for ph,fs,z in zip(p,f,v):
  part=sorted([(str(h),zz)for h,s,zz in zip(ph,fs,z)if s>1e-7],key=lambda t:(t[0]!='LIQUID',t[0]))
  key=tuple(x[0]for x in part); names['+'.join(key)]+=1
  pts=np.array([s[1]for s in part])
  coords=np.c_[*xy(pts[:,0],pts[:,1])]
  if len(key)==2:
   pairs[key].append(coords)
   ties.append(dict(phase1=key[0],phase2=key[1],**{f'{j+1}_{e}':pts[j,i]for j in [0,1]for i,e in enumerate(['Cu','Ni','Zr'])}))
  if len(key)==3 and key not in trips:
   trips[key]=coords
   for i,j in ((0,1),(0,2),(1,2)):pairs[(key[i],key[j])].append(coords[[i,j]])
 save(f'tie_lines_{T}.csv',ties);save(f'assemblages_{T}.csv',[dict(phases=k,nodes=v)for k,v in names.most_common()])
 return xx,yy,fl,pairs,trips
def branches(rows):
 a=np.unique(np.round(np.array(rows).reshape(-1,4),5),axis=0)
 if len(a)<2:return
 b=cKDTree(a)
 mat=b.sparse_distance_matrix(b,.021,output_type='coo_matrix').tocsr()
 nc,l=connected_components(mat)
 for i in range(nc):
  u=np.flatnonzero(l==i)
  if len(u)<2:continue
  h=mat[u][:,u];end=dijkstra(h,indices=0).argmax()
  o=np.argsort(dijkstra(h,indices=end))
  yield a[u[o]].reshape(-1,2,2)
def paint(ax,data,marks=True,T=1565):
 xx,yy,fl,pairs,trips=mesh(T)
 tri=mt.Triangulation(xx,yy)
 ax.tricontourf(tri,fl,levels=[-.1,1e-7,.9999999,1.1],colors=[gray,tan,light],antialiased=False,zorder=.1)
 lines=[]
 for key,x in pairs.items():
  has='LIQUID' in key
  for pts in branches(x):
   u,w=pts[:,0],pts[:,1]
   xyall=np.r_[u,w[::-1]]
   ax.fill(*xyall.T,color=tan if has else gray,linewidth=0,zorder=.4)
   for j,curve in enumerate([u,w]):
    ax.plot(*curve.T,c=teal if has and not j else '#738696',lw=1.28 if has and not j else .56,zorder=1.1)
   ds=np.cumsum(np.r_[0,np.max(np.linalg.norm(np.diff(pts,axis=0),axis=2),axis=1)])
   for f in np.arange(.012,ds[-1],.026 if has else .033):
    lines.append(pts[np.argmin(abs(ds-f))])
 for key,pts in trips.items():
  has='LIQUID'in key
  ax.fill(*pts.T,color=mid if has else '#acbacb',ec='#906736'if has else '#6c8091',lw=.52,zorder=.9)
 ax.add_collection(LineCollection(lines,colors='#7c6b58',linewidths=.36,alpha=.56,zorder=.82))
 for u in np.arange(.1,1,.1):
  for x,y in [([.5*u,1-.5*u],[H*u,H*u]),([u,u+.5*(1-u)],[0,H*(1-u)]),([1-u,.5*(1-u)],[0,H*(1-u)])]:
   ax.plot(x,y,color='#7997a3',alpha=.37,lw=.46,zorder=1.1)
  ax.text(u,-.017,str(round(100*u)),va='top',ha='center',fontsize=9.1)
  ax.text(.5*u-.018,H*u+.003,str(round(100*(1-u))),va='center',ha='right',fontsize=9.1)
  ax.text(1-.5*u+.018,H*u+.003,str(round(100*u)),va='center',ha='left',fontsize=9.1)
 ax.plot([0,1,.5,0],[0,0,H,0],color=navy,lw=1.2,zorder=3)
 for x,y,t in [(0,-.034,'Zr'),(1,-.034,'Ni'),(.5,H+.033,'Cu')]:ax.text(x,y,t,ha='center',va='center',size=15,weight='bold')
 ax.text(.5,-.064,'Ni, ат.%   →',ha='center',size=10.5)
 ax.text(.178,.45,'←   Zr, ат.%',ha='center',rotation=60,size=10.5)
 ax.text(.82,.45,'←   Cu, ат.%',rotation=-60,ha='center',size=10.5)
 for q in [.36,.64]:
  ax.plot([q,.5],[0,H],color='#194460',ls=(0,(4,4)),lw=1.25,zorder=4)
  ax.text(q+(.029 if q>.5 else -.029),.026,format(q,".2f").replace(".",","),weight='bold',color=navy,size=9,ha='center',va='center',bbox={'facecolor':'white','edgecolor':'none','pad':.9,'alpha':.85},zorder=11)
 for x,y,t,rot in [(.095,.066,'L + β-Zr',0),(.480,.246,'L + (Cu,Ni)₁₀Zr₇',59),(.72,.34,'L + Ni₅Zr',-56),(.633,.254,'S',0)]:
  ax.text(x,y,t,size=9.2 if len(t)>1 else 18,color='#263e53',weight='bold',ha='center',va='center',rotation=rot,zorder=5,path_effects=[pe.withStroke(linewidth=2.3,foreground='#ffffff9f')])
 ax.text(.326,.252,'L',size=24,color=teal,weight='bold',ha='center')
 if marks:
  for j,(tag,(c,m,s,txt)) in enumerate(spec.items()):
   a=np.array([ij(r)for r in data if r['group']==tag])
   if not len(a):continue
   ax.scatter(*a.T,s=s,marker=m,c=c,edgecolors='white' if tag!='E' else '#462b05',linewidths=.55,zorder=6+.1*j)
 ax.set(xlim=(-.038,1.038),ylim=(-.081,H+.067),aspect='equal');ax.axis('off')
def top(fig,lab,name,note):
 fig.text(.044,.953,lab,fontsize=10.3,weight='bold',color=teal)
 fig.text(.043,.893,name,fontsize=22.6,weight='bold')
 fig.text(.044,.85,note,fontsize=11.1,color=muted)
def make1(data,T=1565):
 data=[r for r in data if T==1565 or r['T_K']==T]
 assert data
 nodes='29 161 узел' if T==1565 else '16 471 узел'
 classes=Counter(r['class_1565' if T==1565 else 'class_run'] for r in data)
 one=sum(r['class_1565' if T==1565 else 'class_run']=='L+S' and r['phases_1565' if T==1565 else 'phases_run'].count(' + ')==1 for r in data)
 nL,nM,nS=classes['L'],classes['L+S'],classes['S']
 
 fig=plt.figure(figsize=(12.7,8.9))
 top(fig,f'ПРИЛОЖЕНИЕ А     /     ФАЗОВАЯ ПРОВЕРКА                                        {T} К     •     {T-274},85 °C     •     1 атм','Cu–Ni–Zr   |   Изотермическое сечение','Тройная модель Hermana и соавт. (2018)   •   Реконструкция A с параметром Cu–Ni по an Mey   •   '+nodes)
 ax=fig.add_axes([.018,.062,.658,.76]);paint(ax,data,T=T)
 l=.68
 def txt(h,s,z=10.5,c=navy,b=False,x=0):fig.text(l+x,h,s,size=z,color=c,weight='bold'if b else 'normal')
 txt(.787,f'Равновесие при {T} К',13,navy,True)
 for j,(c,s) in enumerate([(light,f'{nL:02d}   однородная жидкость L'),(tan,f'{one:02d}   L и одна твёрдая фаза'),(mid,f'{nM-one:02d}   L и две твёрдые фазы'),(gray,f'{nS:02d}   только твёрдые фазы S')]):
  y=.738-j*.044
  fig.add_artist(Rectangle((l,y-.002),.017,.019,facecolor=c,transform=fig.transFigure,ec='#a5b8bd',lw=.4))
  txt(y,s,x=.027)
 txt(.563,f'Составов с жидкостью и кристаллами — {nM}.',9,muted)
 txt(.501,f'Проверка {len(data)} составов',13,navy,True)
 for j,(tag,(c,m,s,t)) in enumerate(spec.items()):
  y=.456-j*.044
  fig.add_artist(Line2D([l+.008],[y+.005],marker=m,color=c,ms=7.5,ls='',transform=fig.transFigure))
  txt(y,f"{sum(r['group']==tag for r in data):02d}   "+t[2:].lstrip(),x=.027)
 txt(.232,'¹ Результат при подавлении кристаллов.',9.4,muted)
 txt(.202,'Символы учитывают температуру опыта.',9.4,muted)
 txt(.143,'Разрезы   q = x(Ni) / [x(Ni) + x(Zr)]',10.4,navy,True)
 txt(.106,'Слева q = 0,36, справа q = 0,64.',10,muted)
 fig.text(.042,.026,'Точки • Witusiewicz и Sommer (2000), табл. IV и V.   Обозначения соединений указывают тип фазы с возможным замещением Cu и Ni.',size=9.25,color=muted)
 for e in ['png','pdf']:fig.savefig(out/(f'CuNiZr_{T}K.'+e),dpi=205)
 plt.close(fig)
if __name__=='__main__':
 data=builddata()
 for T in [1565,1566,1568]:make1(data,T)
