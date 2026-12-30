import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd, matplotlib.pyplot as plt, matplotlib.tri as tri
from matplotlib.ticker import FuncFormatter
from pathlib import Path
from matplotlib.lines import Line2D
from PIL import Image
from itertools import combinations
import os
os.chdir(Path(__file__).parent)
d=Path('strategy/results')
get=lambda s:pd.read_csv(d/(s+'.csv'))
mpl.rcParams.update({'font.family':'Liberation Serif','font.size':11.5,'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.85,'axes.grid':False,'mathtext.fontset':'stix','axes.labelpad':3,'legend.frameon':False})
blue='#164978';red='#ad3822';teal='#00685c';grey='#707988'
def save(name):
 plt.savefig('fig/'+name+'.png',dpi=375,bbox_inches='tight',pad_inches=.04,facecolor='white')
 plt.savefig('small'+name+'.png',dpi=100,bbox_inches='tight',pad_inches=.04,facecolor='white');plt.close()
def pair(w=7,h=2.65):
 f,ax=plt.subplots(1,2,figsize=(w,h),layout='constrained')
 return f,ax
co=get('theta_Co')
f,(a,b)=pair()
for ax in (a,b):
 ax.grid(True,c='#d6dee2',lw=.6);ax.set_axisbelow(True);ax.set_xticks(np.arange(51,59));ax.set_xlabel('Содержание Zr, ат.%')
a.plot(co.Zr,co.P,'o-',color=blue,label='$P$');a.plot(co.Zr,co.theta,'s--',color=red,label=r'$\Theta$');a.set_ylabel('Энергия, кДж/моль');a.set_ylim(-9.55,-5.94);a.set_yticks([-9,-8,-7,-6]);a.legend(loc='lower right',ncol=2,handletextpad=.4,columnspacing=.8)
b.plot(co.Zr,co.D,'o-',color=blue)
b.set_ylim(1,8);b.set_ylabel('Диаметр, мм')
for ax,t in zip([a,b],['а','б']): ax.set_title(t,loc='left',fontweight='bold',pad=1)
save('co')
f,axs=plt.subplots(2,2,figsize=(6.9,4.75),layout='constrained')
for x,i,l in zip(axs.flat,[1708,1713,1738,1742],['а','б','в','г']):
 x.imshow(np.asarray(Image.open(next(Path('fig').glob(str(i)+'*png'))).convert('RGBA')),interpolation='antialiased');x.axis('off');x.set_title(l,fontweight='bold',loc='left',pad=1)
save('sc')
import shutil
shutil.copy('fig/1589_rId420.png','fig/zr.png')
T=np.array([[0.,0.],[1.,0.],[.5,3**.5/2]])
def points(g,col='at'):
 return np.array([[float(p)/100 for p in s.split('/')] for s in g[col]])@T
def base(ax,s):
 ax.set_aspect('equal');ax.set_xlim(-.09,1.09);ax.set_ylim(-.096,.975);ax.axis('off')
 ax.plot(*T[[0,1,2,0]].T,color='black',lw=.95,zorder=3)
 for i,ss in enumerate(s.split('-')):
  x,y=T[i];ax.text(x,y+(.026 if i==2 else -.030),ss,ha='center',va='bottom' if i==2 else 'top',fontsize=12)
def line(ax,i,val,**kw):
 x=np.eye(3)*val
 j,k=(i+1)%3,(i+2)%3
 ax.plot(*((x[i]+(1-val)*np.eye(3)[[j,k]])@T).T,**kw)
def grid(ax):
 for i in range(3):
  for x in np.arange(.2,1,.2):
   line(ax,i,x,color='#bcc5cc',lw=.56,zorder=0)
r=np.array([160.3,124.6,143.2]);o=(1/r)/sum(1/r)
f,(a,b)=pair(7.15,3.1)
for ax in (a,b):
 base(ax,'Zr-Ni-Al');ax.scatter(*(o@T),s=24,c='black',zorder=5)
i,j=np.triu_indices(101)
cs=np.column_stack([i,j-i,100-j])/100
a.tricontour(*(cs@T).T,((cs-o)**2)@r,[1,4,9,16,25,36,49,64],linewidths=1,colors=[blue])
for i,ss in enumerate(['Zr','Ni','Al']):
 j,k=(i+1)%3,(i+2)%3
 a.plot(*np.stack([T[i],(r[k]*T[j]+r[j]*T[k])/(r[j]+r[k])]).T,ls='--',color=red,lw=1.2)
 line(b,i,o[i],color=blue,lw=1.15)
 for sign,t in [('+',o*.47+.53*np.eye(3)[i]),('−',o*.29+.71*(np.ones(3)-np.eye(3)[i])/2)]:
  b.text(*(t@T),ss+sign,ha='center',va='center',fontsize=11)
for ax,l in [(a,'а'),(b,'б')]:
 ax.text(0,.88,l,fontsize=13,fontweight='bold');ax.annotate('O',o@T,xytext=(6,4),textcoords='offset points',bbox=dict(fc='white',ec='none',pad=.2),fontstyle='italic')
save('geom')
f,(a,b)=pair(7.2,3.3)
w=get('sector_roots')
q=pd.read_csv('strategy/data/candidates.csv')
for ax,s,t in zip([a,b],['Zr-Ni-Al','Zr-Cu-Al'],['а','б']):
 base(ax,s);grid(ax);ax.text(0,.88,t,fontsize=13,fontweight='bold')
 p=points(q[(q['map']=='Gallego')&(q.system==s)])
 z=points(w[(w['mode']=='third')&(w.system==s)].sort_values('rank'))
 ax.scatter(*p.T,fc='none',ec=blue,s=69,lw=1.2,label='Опубликованные точки',zorder=6)
 ax.scatter(*z.T,c=red,marker='x',s=42,lw=1.7,label='Регуляризация',zorder=7)
 for i,xy in enumerate(z[:2]):
  ax.annotate(str(i+1),xy,xytext=(0,9) if i==0 else (-13,4),textcoords='offset points',color=red,fontsize=12,fontweight='bold')
f.legend(*a.get_legend_handles_labels(),loc='outside lower center',ncol=2,handletextpad=.25)
save('maps')
v=get('paired_by_system').sort_values('third')
f,a=plt.subplots(figsize=(7.05,3.7),layout='constrained')
y=np.arange(len(v));a.set_yticks(y,[z.replace('-','–') for z in v.system]);a.set_xlabel('Среднее расстояние до лучших составов, ат.%')
a.set_xticks(np.arange(0,25,2));a.set_xlim(0,24);a.set_axisbelow(True)
a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
a.grid(axis='x',lw=.5,color='#bec8cc')
for t in y:a.axhline(t+.5,c='#d6dee2',lw=.5)
for k,(name,label,mark,col) in enumerate([('Gallego','Карты статей','o',blue),('A0','Уравнения (2.4.5)','^',grey),('third','$W$, $p=1/3$','s',red)]):
 a.scatter(v[name],y+(1-k)*.223,marker=mark,s=26,fc=col,ec=col,label=label)
a.legend(loc='lower right',fontsize=10.5,handletextpad=.4,framealpha=1,frameon=True,edgecolor='none')
save('compare')
f,(a,b)=pair(7.4,3.6)
Y=np.array([[50,40],[66.6666666667,11.1111111111],[66.66666666667,33.33333333333]])
c=np.array(get('centres').query('mode=="A0"')['at'].iloc[0].split('/')[:2],float)
A=np.array([[160.3+143.2,143.2],[143.2,124.6+143.2]])
w,O=np.linalg.eigh(A);ang=np.linspace(0,2*np.pi,400);v=Y[0]-c
curve=O@np.diag(np.sqrt(v@A@v/w))@np.stack([np.cos(ang),np.sin(ang)])+c[:,None]
a.fill(*Y.T,fc='#e3f1f3',ec=teal);a.plot(*curve,'--',color=blue,lw=1.05)
for z,l,off in zip(Y,['Zr₅Ni₄Al','Zr₆NiAl₂','Zr₂Ni'],[(-17,8),(-52,-10),(6,5)]):
 a.scatter(*z,c=blue,s=23,zorder=5);a.annotate(l,z,xytext=off,textcoords='offset points',fontsize=10)
a.set(xlim=(40,80),ylim=(6,46),xticks=range(40,81,10))
ni=get('theta_Ni')
for label,col,mark,ms in [('<5','#9eaebb','o',28),('5–8',blue,'s',29),('10–12',teal,'^',42),('15 мм','black','D',43)]:
 ind=[x=='<5' if label=='<5' else x in ['5','6','7','8'] if label=='5–8' else x in ['10','11','12'] if label=='10–12' else x=='15' for x in ni.D]
 p=np.array([list(map(float,z.split('/')))[:2] for z in ni[ind]['at']])
 b.scatter(*p.T,label=label,s=ms,c=col,marker=mark)
b.set(xlim=(50,70),ylim=(17.8,35),xticks=[50,55,60,65,70],yticks=[20,25,30,35])
for ax,l in zip([a,b],['а','б']):
 ax.grid(color='#d5dce2',lw=.55);ax.set_axisbelow(True);ax.set_xlabel('Zr, ат.%');ax.set_ylabel('Ni, ат.%');ax.set_title(l,loc='left',fontweight='bold',pad=1)
 ax.scatter(*c,marker='*',s=135,ec='white',lw=.35,color=red,zorder=6)
 ax.annotate('центр',c,xytext=(-49,-18) if ax is a else (-47,-28),textcoords='offset points',color=red,arrowprops=dict(arrowstyle='-',color=red,lw=.9),fontsize=10.5,bbox=dict(fc='white',ec='none',pad=.4))
f.legend(*b.get_legend_handles_labels(),loc='outside lower center',ncol=4,columnspacing=1.3,handletextpad=.2)
save('centre')
