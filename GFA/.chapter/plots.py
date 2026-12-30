import csv,os
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
out=Path(__file__).parent
base=Path(os.environ['D'])
def rows(filename):
 with (base/filename).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
pts=[r for r in rows('data_audit.csv') if r['series']!='Wada2009']
pred=[r for r in rows('predictions.csv') if r['run']=='base']
mpl.rcParams.update({'font.family':'Times New Roman','font.size':11,'mathtext.fontset':'stix','xtick.direction':'in','ytick.direction':'in','axes.linewidth':.8})
def export(f,n):
 f.savefig(out/(n+'.png'),dpi=420,facecolor='white')
 f.savefig(out/(n+'-test.png'),dpi=132,facecolor='white')
 plt.close(f)
red='#c41812'
blue='#1643ad'
green='#006f3b'
def tri():
 fig=plt.figure(figsize=(8.4,3.37))
 h=50*np.sqrt(3)/2
 for j,s in enumerate(['Ni','Co','Cu']):
  ax=fig.add_axes([.004+j*.332,.18,.329,.81])
  ax.set_aspect('equal')
  ax.axis('off')
  ax.set_xlim(-6,56);ax.set_ylim(-8,h+7)
  ax.plot([0,50,25,0],[0,0,h,0],lw=.88,color='k')
  for i in range(1,10):
   u=i/10
   c='.68' if i%2==0 else '.84'
   for x,y in [([25*u,50-25*u],[h*u,h*u]),([50*u,25+25*u],[0,h*(1-u)]),([50*u,25*u],[0,h*u])]:
    ax.plot(x,y,color=c,lw=.45,zorder=0)
   if i%2==0:
    ax.text(50*u,-1.4,str(35+i*5),va='top',ha='center',fontsize=9.5)
    ax.text(25*u-1.45,h*u,str(50-i*5),ha='right',va='center',fontsize=9.5)
    ax.text(50-25*u+1.45,h*u,str(15+i*5),ha='left',va='center',fontsize=9.5)
  ax.text(25,-6.7,'Zr',ha='center',va='center',fontsize=11.5)
  ax.text(4,22.7,'Al',ha='center',va='center',rotation=60,fontsize=11.5)
  ax.text(46,22.7,s,ha='center',va='center',rotation=-60,fontsize=11.5)
  ax.text(25,h+3.6,'абв'[j],ha='center',va='center',fontsize=14,fontweight='bold')
  def draw(p,m,c,sz,edge,w,z):
   a,b=float(p['a'])-35,float(p['b'])-15
   x,y=a+b*.5,b*np.sqrt(3)/2
   ax.plot(x,y,marker=m,ms=sz,mfc=c,mec=edge,mew=w,zorder=z,ls='none')
  for p in pts:
   if p['system']!=s:continue
   if p['best']=='True':draw(p,'o','#ffcd59',7.9,'k',.8,4)
   else: draw(p,'o','.52',3.55,'white',.27,2)
  for p in pred:
   if p['system']!=s:continue
   if p['model']=='Gallego2':draw(p,'*',red,10.3,red,.45,7)
   if p['model']=='Toop2':draw(p,'*',blue,10.3,blue,.45,6)
   if p['model']=='Theta2':draw(p,'o','none',12.3,green,1.2,5)
   if p['model']=='P_HSS':draw(p,'s','k',5.6,'k',.5,4)
   if p['model']=='Gallego1':draw(p,'D','none',6.3,red,1.15,4)
 def mark(lbl,s,c,e,sz,w):
  return Line2D([],[],marker=s,mfc=c,mec=e,mew=w,ms=sz,label=lbl,ls='none')
 marks=[mark('Эксперимент','o','.52','.52',4,.3),mark('Наибольший $D_{\\mathrm{max}}$','o','#ffcd59','k',7.5,.8),mark('Gallego, I','D','none',red,6,1.1),mark('Gallego, II','*',red,red,10,.5),mark('Toop, II','*',blue,blue,10,.5),mark('Θ($H_0$), II','o','none',green,10,1.2),mark('min $P_{\\mathrm{HSS}}$','s','black','k',5.5,.5)]
 fig.legend(handles=marks,loc='lower center',bbox_to_anchor=(.5,.004),frameon=False,ncol=4,fontsize=10.4,handlelength=1.25,handletextpad=.42,columnspacing=1.68,borderpad=.15,labelspacing=.3)
 export(fig,'ternary')
def cuts():
 fig,axs=plt.subplots(1,2,figsize=(8.3,3.07))
 fig.subplots_adjust(left=.072,right=.987,top=.86,bottom=.207,wspace=.24)
 for j,s in enumerate(['Ni','Co']):
  ax=axs[j];al=[15,16][j]
  t=sorted([p for p in pts if p['system']==s and float(p['c'])==al],key=lambda p:float(p['a']))
  x=np.array([float(p['a']) for p in t]);y=np.array([float(p['mm']) for p in t]);eq=np.array([p['relation']=='eq' for p in t])
  ax.set(xlim=[(51,67),(50.5,58.5)][j],ylim=[(0,17),(0,8)][j],xticks=x.astype(int),yticks=[range(0,16,3),range(0,9,2)][j])
  ax.tick_params(labelsize=11,top=True,right=True,length=3,pad=4)
  ax.set_xlabel('Zr, ат. %',fontsize=12,labelpad=3)
  ax.set_ylabel(r'$D_{\mathrm{max}}$, мм',fontsize=12,labelpad=3)
  ax.set_title(['а','б'][j],fontsize=14,fontweight='bold',pad=5)
  ax.plot(x[eq],y[eq],'-o',color='k',ms=5,lw=.84)
  ax.text(.04,.93,['Zr$_{x}$Ni$_{85-x}$Al$_{15}$','Zr$_{x}$Co$_{84-x}$Al$_{16}$'][j],fontsize=11.7,va='top',ha='left',transform=ax.transAxes)
  ax.plot(55,5 if not j else 7,'*',ms=13,mec=red,mfc=red,zorder=10)
  for u in x[~eq]:
   ax.plot(u,5,marker='o',mfc='white',mec='k',ms=5)
   ax.annotate('',xy=(u,2.25),xytext=(u,4.86),arrowprops=dict(arrowstyle='->',lw=.9,color='k',shrinkA=1,shrinkB=0))
 export(fig,'cuts')
tri()
cuts()
def losses():
 f,axs=plt.subplots(1,3,figsize=(8.55,2.95))
 f.subplots_adjust(left=.14,right=.982,bottom=.302,top=.875,wspace=.2)
 values={(r['run'],r['system'],r['model'],int(r['k'])):r for r in rows('metrics.csv') if r['task']=='B' and r['rule']=='direct'}
 for j,(s,hi) in enumerate([('Ni',15),('Co',5),('Mg',1)]):
  ax=axs[j];ax.set_xlim(-.06*hi,hi*1.065);ax.set_ylim(3.5,-.5)
  ax.set_yticks(np.arange(4))
  ax.set_yticklabels([r'$P_{\mathrm{HSS}}$',r'$\Theta(H_0)$, II','RF (825)','RF (686)'] if j==0 else ['']*4,fontsize=12)
  ax.tick_params(axis='y',length=0,pad=7)
  ax.tick_params(top=True,axis='x',labelsize=11)
  ax.set_xticks([[0,3,6,9,12,15],[0,1,2,3,4,5],[0,.25,.5,.75,1]][j])
  if j==2: ax.set_xticklabels(['0','0,25','0,5','0,75','1'])
  ax.set_xlabel(r'$\Delta D$, мм',fontsize=12,labelpad=1)
  ax.set_title('абв'[j]+'    '+['Zr–Ni–Al','Zr–Co–Al','Mg–Cu–Gd'][j],fontsize=12.5,pad=6)
  ax.grid(axis='x',alpha=.55,lw=.42,zorder=-2)
  for q in [.5,1.5,2.5]:ax.axhline(q,lw=.5,color='.75',zorder=-1)
  for y,(run,m) in enumerate([('base','P_HSS'),('base','Theta2'),('base','RF'),('strict','RF')]):
   for k,dy,marker,cc in [(1,-.16,'o',red),(3,.16,'s',blue)]:
    r=values[run,s,m,k]
    lo,up=float(r['loss_lower']),float(r['loss_upper'])
    if up>lo:
     ax.plot([lo,up],[y+dy]*2,color=cc,lw=1.1,zorder=4)
     ax.plot(lo,y+dy,marker,ms=5.9,mfc='white',mec=cc,mew=1,zorder=5)
    ax.plot(up,y+dy,marker,ms=5.6,mfc=cc,mec=cc,mew=.8,zorder=5)
 handles=[Line2D([],[],marker=mark,ms=6,mfc=c,mec=c,ls='none',label=label) for mark,c,label in [('o',red,'одна плавка'),('s',blue,'три плавки')]]
 f.legend(handles=handles,loc='lower center',bbox_to_anchor=(.54,0),ncol=2,frameon=False,fontsize=12,borderpad=.2,handletextpad=.25)
 export(f,'loss')
losses()
