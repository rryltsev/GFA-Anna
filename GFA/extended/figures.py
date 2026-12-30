from init import *
import numpy as np,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as pl
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from matplotlib import font_manager
if 'Times New Roman' in [k.name for k in font_manager.fontManager.ttflist]:face='Times New Roman'
else:face='DejaVu Serif'
mpl.rcParams.update({'font.family':face,'font.size':12,'mathtext.fontset':'stix','xtick.direction':'in','ytick.direction':'in','axes.linewidth':.8})
d=pd.read_csv('scores.csv').query("run=='base'").merge(pd.read_csv('data/obs.csv'),on='id')
pred=pd.read_csv('centers.csv').query("run=='base'")
clr=['#b81d14','#174d99','#117866','#c38108','#636363']
red,blue,green,orange,grey=clr
comma=FuncFormatter(lambda x,i:f'{x:g}'.replace('.',','))
Path('figures').mkdir(exist_ok=True)
def out(f,name):
 for ext in ['png','pdf']:f.savefig('figures/'+name+'.'+ext,dpi=420,facecolor='white',bbox_inches='tight',pad_inches=0.055)
 pl.close(f)
def key(symbol,c,label,sz=7,stroke='black',lw=.6):
 return Line2D([],[],color='none',marker=symbol,markerfacecolor=c,markeredgecolor=stroke,markeredgewidth=lw,ms=sz,label=label,ls='none')
def legend(f,handles,n):
 f.legend(handles=handles,ncol=n,frameon=False,loc='lower center',bbox_to_anchor=(.51,-.035),fontsize=11,handlelength=1,handletextpad=.4,columnspacing=1.35)
def axes(ax,let):
 ax.set_title(let,weight='bold',pad=4)
 ax.xaxis.set_major_formatter(comma);ax.yaxis.set_major_formatter(comma)
 ax.tick_params(labelsize=10.5,right=True,top=True)
 ax.grid(color='.88',lw=.5,zorder=0)
 ax.set_axisbelow(True)
def rod():
 f=pl.figure(figsize=(8.1,3.28))
 l=f.add_axes([.072,.255,.398,.639]);r=f.add_axes([.587,.255,.397,.639])
 p=d[d.series=='P'];axes(l,'а');axes(r,'б')
 legend_items=[]
 symbols=[('v','white'),('s','#8ca7c3'),('o',blue),('*',red)]
 for i,(mk,color) in enumerate(symbols,2):
  use=p[p.y==i]
  l.scatter(use.a,use.c,c=color,s=132 if i==5 else 44,marker=mk,ec='.15',lw=.65,zorder=4)
  legend_items.append(key(mk,color,str(i)+' мм',11 if i==5 else 6.5))
 l.set(xlim=(58.52,62.22),ylim=(.2,3.82),xlabel='Ni, ат. %',ylabel='P, ат. %',xticks=[59,59.5,60,60.5,61,61.5,62],yticks=np.arange(.5,3.6,.5))
 u=p[p.src.str.contains('Table 1')].sort_values('c')
 r.plot(u.c,u.y,'-o',c='k',lw=1,ms=5)
 r.plot(2,5,'*',ms=13,c=red,zorder=4)
 r.plot(1.5,4,'o',mfc='w',mec='k',ms=6)
 r.set(xlim=(.78,3.7),ylim=(1.67,5.38),xlabel='P, ат. %',ylabel=r'$D_{\rm max}$, мм',xticks=u.c,yticks=[2,3,4,5])
 legend(f,legend_items+[key('o','w','по дифрактограмме (б)',6,'k',1)],5)
 out(f,'2.3.37')
def al():
 f=pl.figure(figsize=(8.1,3.45))
 handles=[]
 for i,s in enumerate(['AlNi','AlMn']):
  a=f.add_axes([.07+i*.505,.25,.415,.646]);g=d[d.series==s]
  axes(a,'аб'[i])
  a.set(xlabel='Co, ат. %',ylabel=SYS[s][-1]+', ат. %',xlim=(0,15),ylim=(0,15),xticks=range(0,15,2),yticks=range(0,15,2))
  a.plot([0,12],[12,0],ls='--',lw=.9,c='.35')
  a.text(8.4,8.7,'88 ат. % Al',fontsize=10.5,color='.2')
  a.annotate('',xy=(7.8,4.2),xytext=(9.2,8.5),arrowprops=dict(arrowstyle='-',color='.28',lw=.75))
  for phase,mk,col,lab in [('AM','o',red,'Аморфная фаза'),('AC','s','white','Аморфная и кристаллическая фазы'),('CR','^','black','Кристаллическая фаза')]:
   u=g[g.phase==phase]
   a.scatter(u.b,u.c,c=col,s=48 if phase=='AM' else 36,marker=mk,ec=blue if phase=='AC' else 'k',lw=1 if phase=='AC' else .5,zorder=3)
   if i==0:handles.append(key(mk,col,lab,7,blue if phase=='AC' else 'k',1 if phase=='AC' else .5))
 legend(f,handles,3)
 out(f,'2.3.38')
def ternary():
 f=pl.figure(figsize=(8.1,4.24))
 for i,s in enumerate(['Co','Fe']):
  ax=f.add_axes([.004+.498*i,.12,.494,.85]);ax.set_aspect('equal');ax.axis('off')
  h=50*np.sqrt(3)
  ax.set(xlim=(-10,110),ylim=(-9,h+12))
  ax.plot([0,100,50,0],[0,0,h,0],c='k',lw=.8)
  ax.text(50,h+6,'аб'[i],fontsize=14,weight='bold',ha='center')
  for q in range(20,100,20):
   u=q/100
   for xx,yy in [([50*u,100-50*u],[h*u,h*u]),([q,50+q/2],[0,h*(1-u)]),([q,q/2],[0,h*u])]:
    ax.plot(xx,yy,c='.8',lw=.55,zorder=0)
   ax.text(q,-1.3,str(q),ha='center',va='top',fontsize=10)
   ax.text(50*u-1.7,h*u,str(100-q),ha='right',va='center',fontsize=10)
   ax.text(100-50*u+1.8,h*u,str(q),ha='left',va='center',fontsize=10)
  e=SYS[s]
  ax.text(50,-9,e[0],ha='center');ax.text(12,45,e[2],rotation=60,ha='center');ax.text(88,45,e[1],rotation=-60,ha='center')
  for gcol,col in [(0,'#9b9b9b'),(1,'#1562a0')]:
   z=d[(d.series==s)&(d.y==gcol)]
   ax.scatter(z.a+z.b/2,z.b*h/100,s=4.3 if gcol==0 else 6,color=col,lw=0,zorder=2)
  for mm,mk,fc,ec,sz in [('P_HSS','s','#ffcb57','k',65),('T2','*',red,'#580000',160)]:
   t=pred[(pred.system==s)&(pred.model==mm)].iloc[0]
   x,y=(t.raw_a,t.raw_b) if mm=='T2' else (t.a,t.b)
   ax.scatter(x+y/2,y*h/100,s=sz,marker=mk,c=fc,edgecolor=ec,lw=.7,zorder=4)
 legend(f,[key('o','#1562a0',r'$\Delta q$ > 0,57 Å$^{-1}$',5,'none'),key('o','#9b9b9b',r'$\Delta q$ ≤ 0,57 Å$^{-1}$',5,'none'),key('s','#ffcb57',r'min $P_{\rm HSS}$',7),key('*',red,r'$\Theta(H_0)$, II',12,'#580000')],4)
 out(f,'2.3.39')
if __name__=='__main__':rod();al();ternary()

