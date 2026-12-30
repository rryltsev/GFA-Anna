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
def ij(r):return xy(float(r['xAl']),float(r['xNi']))
def fl(v,d=1):return f'{v:.{d}f}'.replace('.',',')
def paint(ax,data,ctrl,marks=True,labels=True):
 g=np.load(out/'grid240.npz')
 xx,yy=xy(g['AL'],g['NI']);ph=g['phase'];F=np.nan_to_num(g['amount']);Y=g['xphase'];v=(F*(ph=='LIQUID')).sum(1)
 tri=mt.Triangulation(xx,yy)
 ax.fill([0,1,.5],[0,0,H],fc='#d6efed',lw=0,zorder=0)
 ax.tricontourf(tri,v,levels=[-.1,1e-7],colors=['#b6bbc6'],antialiased=False,zorder=.1)
 # Smooth boundary from actual equilibrium liquid compositions in L+S and L+S1+S2.
 fronts=[]
 for idp in sorted(set(ph.ravel())-{'','LIQUID'}):
  use=(ph==idp).any(1)&(ph=='LIQUID').any(1)
  z=Y[use][ph[use]=='LIQUID']
  u=Y[use][ph[use]==idp]
  liquid=np.c_[*xy(z[:,0],z[:,1])];solid=np.c_[*xy(u[:,0],u[:,1])]
  order=np.argsort(liquid[:,np.ptp(liquid,axis=0).argmax()])
  assert np.linalg.norm(np.diff(liquid[order],axis=0),axis=1).max()<.01
  polygon=np.vstack([liquid[order],solid[order[::-1]]])
  ax.fill(*polygon.T,color='#f5cf9f',lw=0,zorder=.3)
  ax.plot(*liquid[order].T,color=teal,lw=1.45,zorder=2)
  for j in order:
   fronts.append(dict(solid=idp,al_L=z[j,0],ni_L=z[j,1],zr_L=z[j,2],al_S=u[j,0],ni_S=u[j,1],zr_S=u[j,2]))
 save('tie_lines.csv',fronts)
 # A tie-line sample, using the actual vertices returned by Gibbs minimization.
 lines=[];divs=set();triangles=set()
 for j in np.where((F>1e-7).sum(1)>1)[0]:
  take=F[j]>1e-7;z=Y[j][take];ps=ph[j][take]
  coords=np.c_[*xy(z[:,0],z[:,1])]
  if len(z)==2:
   if 'LIQUID' not in ps:continue
   u=coords[np.where(ps=='LIQUID')[0][0]]
   k=tuple(sorted(ps))+(round(44*u[0]),round(44*u[1]))
   if k not in divs:divs.add(k);lines.append(coords)
  elif len(z)==3:
   k=tuple(sorted(ps))
   if k in triangles:continue
   triangles.add(k)
   ax.fill(coords[:,0],coords[:,1],ec='#af805d',fc='#c6a989',lw=.55,alpha=.68,zorder=.8)
 ax.add_collection(LineCollection(lines,colors='#ad7b52',linewidths=.38,alpha=.58,zorder=1))
 for u in np.arange(.1,1,.1):
  for x,y in [([.5*u,1-.5*u],[H*u,H*u]),([u,u+.5*(1-u)],[0,H*(1-u)]),([1-u,.5*(1-u)],[0,H*(1-u)])]:
   ax.plot(x,y,color='#7997a3',alpha=.37,lw=.46,zorder=1.1)
  ax.text(u,-.017,str(round(100*u)),va='top',ha='center',fontsize=9.1)
  ax.text(.5*u-.018,H*u+.003,str(round(100*(1-u))),va='center',ha='right',fontsize=9.1)
  ax.text(1-.5*u+.018,H*u+.003,str(round(100*u)),va='center',ha='left',fontsize=9.1)
 ax.plot([0,1,.5,0],[0,0,H,0],color=navy,lw=1.2,zorder=3)
 for x,y,t in [(0,-.034,'Zr'),(1,-.034,'Ni'),(.5,H+.033,'Al')]:ax.text(x,y,t,ha='center',va='center',size=15,weight='bold')
 ax.text(.5,-.064,'Ni, ат.%   →',ha='center',size=10.5)
 ax.text(.178,.45,'←   Zr, ат.%',ha='center',rotation=60,size=10.5)
 ax.text(.82,.45,'←   Al, ат.%',rotation=-60,ha='center',size=10.5)
 for q in [.36,.64]:
  ax.plot([q,.5],[0,H],color='#194460',ls=(0,(4,4)),lw=1.25,zorder=4)
  ax.text(q+(.029 if q>.5 else -.029),.026,fl(q,2),weight='bold',color=navy,size=9,ha='center',va='center',bbox={'facecolor':'white','edgecolor':'none','pad':.9,'alpha':.85},zorder=11)
 if labels:
  labs=[(.153,.74,'L + Al₃Zr'),(.094,.619,'L + Al₂Zr'),(.060,.518,'L + Al₃Zr₂'),(.067,.43,'L + Al₄Zr₅'),(.082,.110,'L + β-Zr'),(.496,.430,'L + B2'),(.86,.078,'L + γ'),(.747,.045,'L + Ni₇Zr₂')]
  for k,(n,a,t)in enumerate(labs):
   if k==0:n=.057
   if k==1:n=.047
   if k==5:n=.506
   if k==6:n=.887
   if k==7:n=.74
   if k==3:a=.411;n=.042
   if k==2:n=.042
   if k==4:n=.049;a=.101
   tx,ty=xy(a,n)
   if k==0:tx,ty=.440,.689
   if k==1:tx,ty=.401,.517
   if k==2:tx,ty=.338,.441
   if k==3:tx,ty=.271,.356
   if k==4:tx,ty=.099,.093
   if k==5:tx,ty=.709,.387
   if k==6:tx,ty=.932,.06
   if k==7:tx,ty=.772,.036
   if k in [0,1,2,3]:rot=[60,42,29,55][k]
   elif k in [5,6]:rot=-60
   else:rot=0
   ax.text(tx,ty,t,fontsize=9.7 if k in [0,5] else 8.35,weight='semibold',rotation=rot,zorder=6,ha='center',va='center',color='#5f402d',path_effects=[pe.withStroke(linewidth=2.7,foreground='#ffedd5')])
  ax.text(.5,.343,'L',fontsize=24,weight='bold',ha='center',va='center',color=teal)
 if marks:
  specs=[(data,'P','o',navy,23),(ctrl,'a','x','#8368bc',32),(data,'B','s',orange,44),(data,'S','s',orange,44),(data,'R','s',orange,44),(data,'H','D',red,51)]
  for z,(sub,tag,m,c,s) in enumerate(specs):
   uv=np.array([ij(r) for r in sub if r['status']==tag])
   if len(uv):
    args=dict(edgecolors='white',linewidths=.62) if m!='x' else dict(linewidths=1.5)
    ax.scatter(*uv.T,s=s,c=c,marker=m,zorder=7+z/10,**args)
 ax.set(xlim=(-.038,1.038),ylim=(-.081,H+.067),aspect='equal');ax.axis('off')
def top(fig,lab,name,note):
 fig.text(.044,.957,lab,fontsize=10.3,weight='bold',color=teal)
 fig.text(.043,.898,name,fontsize=22.8,weight='bold')
 fig.text(.044,.855,note,fontsize=11.2,color=muted)
def legend(fig):
 def t(x,y,s,**kw):
  fig.text(x,y,s,**kw)
 left=.705
 t(left,.785,'Фазовое состояние',size=13,weight='bold')
 for i,(color,title)in enumerate([('#d6efed','Однородная жидкость L'),('#f5cf9f','L и одна твёрдая фаза'),('#cfb292','L и две твёрдые фазы'),('#b6bbc6','Только твёрдые фазы')]):
  y=.743-i*.039;fig.add_artist(Rectangle((left,y-.002),.017,.019,fc=color,ec='#b3bbc3',lw=.4,transform=fig.transFigure));t(left+.027,y,title,size=10.3)
 t(left,.557,'Составы из таблиц 1 и 2',size=13,weight='bold')
 for i,(c,m,ss) in enumerate([(navy,'o','75  для первого сравнения'),(red,'D','7    вне интервалов § 3.1'),(orange,'s','9    дополнительных проверок'),('#8368bc','x','33  шага с пометой a')]):
  y=.512-i*.042;fig.add_artist(Line2D([left+.007],[y+.006],marker=m,markersize=7.5,color=c,transform=fig.transFigure));t(left+.027,y,ss,size=10.1)
 t(left,.323,'Два разреза',size=13,weight='bold')
 t(left,.283,'q = x(Ni) / [x(Ni) + x(Zr)]',size=11)
 t(left,.246,'Слева q = 0,36, справа q = 0,64.',size=10,color=muted)
 t(left,.168,'Ограничение модели',size=12.3,weight='bold',color=red)
 t(left,.122,'Без тройных соединений модель',size=10.2)
 t(left,.090,'воспроизводит 2 из 33 пометок a.',size=10.2)
def make1(data,ctrl):
 fig=plt.figure(figsize=(13.1,9.25))
 top(fig,'ПРИЛОЖЕНИЕ А     /     ФАЗОВАЯ ПРОВЕРКА                                            1565 К     •     1291,85 °C     •     1 атм','Al–Ni–Zr   |   Изотермическое сечение','Бинарная экстраполяция CALPHAD по Муггиану, вариант A   •   29 161 узел   •   Тройные соединения не включены')
 ax=fig.add_axes([.025,.065,.66,.76]);paint(ax,data,ctrl)
 legend(fig)
 fig.text(.045,.024,'SGTE    /    Ansara et al. (1997), Fischer & Colinet (2015), Wang et al. (2007)      •      Эксперимент    /    Witusiewicz & Sommer (1999)',size=9.25,color=muted)
 fig.savefig(out/'AlNiZr_1565K.png',dpi=207);fig.savefig(out/'AlNiZr_1565K.pdf');plt.close(fig)
def make2(data,ctrl):
 fig=plt.figure(figsize=(11.4,6.5))
 top(fig,'СОПОСТАВЛЕНИЕ ИЗОТЕРМЫ С ОПЫТАМИ','Где модель пропускает твёрдую фазу','Полосы показывают фазовые области, маркеры — составы отдельных добавок. Ось абсцисс общая.')
 for i,q in enumerate([.64,.36]):
  ax=fig.add_axes([.174,.506-i*.349,.777,.266])
  ax.set(xlim=(0,100),ylim=(-.58,3.89))
  runs=([1,2,3] if not i else [4,5])
  for level in [3,2]:
   ax.barh(level,100,height=.7,color='#d6efed')
  for a,b in ([ (8,28),(54,66)]if not i else [(29,81)]):
   ax.barh(3,b-a,left=a,height=.7,color='#edba85')
   ax.text((a+b)/2,3,fl(a,0)+'–'+fl(b,0),size=9.8,color='#67320e',weight='bold',ha='center',va='center')
  if i:
   a,b=52.7716608,91.1056497
   ax.barh(2,b-a,left=a,height=.7,color='#edba85');ax.text((a+b)/2,2,'52,77–91,11',size=9.8,ha='center',va='center',weight='bold',color='#67320e')
  else:ax.text(50,2,'L на всём разрезе',ha='center',va='center',weight='bold',size=9.8,color=teal)
  for j,run in enumerate(runs):
   y=1-.64*j
   ax.axhline(y,lw=.65,color='#c6d0da')
   for tg,m,col in [('P','o',navy),('B','s',orange),('R','s',orange),('S','s',orange),('a','x','#7957b1'),('H','D',red)]:
    xx=[float(r['xAl'])*100 for r in data+ctrl if int(r['series'])==run and r['status']==tg]
    if xx:ax.scatter(xx,[y]*len(xx),s=31 if tg=='P'else 42,marker=m,c=col,**(dict(linewidths=.65,edgecolors='white') if m!='x'else dict(linewidths=1.45)),zorder=6)
  ax.set_yticks([3,2]+[1-.64*j for j in range(len(runs))],['§ 3.1 статьи','Расчёт A']+['Опыт '+str(t) for t in runs],fontsize=10)
  ax.set_xticks(np.arange(0,101,10));ax.set_axisbelow(True);ax.grid(axis='x',lw=.45,color='#bdcfd8');ax.tick_params(length=0,pad=6,labelsize=9.5)
  ax.spines[:].set_visible(False);ax.text(-.165,1.012,'q = '+fl(q,2),transform=ax.transAxes,color=teal,weight='bold',size=12)
  if i:ax.set_xlabel('Содержание Al, ат.%',size=10.8,labelpad=4)
 items=[Patch(color='#d6efed',label='Жидкость'),Patch(color='#edba85',label='С твёрдой фазой')]+[Line2D([],[],marker=m,color=c,ls='',label=t,ms=6.4)for m,c,t in [('o',navy,'75 составов'),('D',red,'7 вне § 3.1'),('s',orange,'Ещё 9 проверок'),('x','#7957b1','33 пометки a')]]
 fig.legend(handles=items,ncol=6,loc='lower center',frameon=False,bbox_to_anchor=(.5,.003),fontsize=9.5,handlelength=1.3,columnspacing=1.55)
 fig.savefig(out/'cuts.png',dpi=200);fig.savefig(out/'cuts.pdf');plt.close(fig)
if __name__=='__main__':
 d,c=assemble();make1(d,c);make2(d,c)
