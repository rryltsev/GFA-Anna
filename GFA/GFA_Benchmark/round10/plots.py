from indexer import O,rows
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'xtick.labelsize':9,'ytick.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#263D50','xtick.color':'#334C5E','ytick.color':'#334C5E','axes.titleweight':'bold','axes.titlecolor':'#123E51','axes.titlesize':10.4})
sea='#086960';coral='#AE4122';navy='#244F71'
def base(ax,title,xlab,ys):
 ax.tick_params(length=0,pad=4);ax.grid(axis='y',color='#D0DDE2',linewidth=.65);ax.set_axisbelow(True)
 ax.set_title(title,loc='left',pad=10)
 ax.set_xlabel(xlab,labelpad=6);ax.set_yticks(ys)
def num(x):return float(x.replace(',','.'))
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,2.49))
fig.subplots_adjust(left=.072,bottom=.23,top=.82,right=.98,wspace=.26)
base(a,'Разные составы  ·  № 108','Содержание Ga, ат.%',[0,2,4,6,8,10])
a.set_ylabel('Диаметр, мм');a.set_ylim(-.3,11)
t=rows(O/'Ce_сверка.csv');x=[int(j['formula'].split('Ga')[1].split('Cu')[0])for j in t]
a.set_xticks(x);a.set_xlim(3.5,15.6)
a.vlines(x,0,[num(j['Dc_mm'])for j in t],color='#BFD8D7',lw=2.8)
a.scatter(x,[num(j['Dc_mm'])for j in t],s=39,color=sea,zorder=3)
base(b,'Один состав  ·  № 82','Содержание Ce в сырье, мас.%',[0,5,10,15,20])
t=rows(O/'Ce_партии.csv')
b.set_xticks([96,97,98,99,100]);b.set_xlim(95.92,100.12);b.set_ylim(-.5,22)
for k,v in enumerate(t):
 x=num(v['Ce_XRF_wt']);y=num(v['Dc_mm'])
 b.scatter(x,y,s=52 if k<2 else 35,color=coral if k<2 else navy,marker='^' if k<2 else 'o',zorder=3)
b.text(97.89,19.35,'≥ 20 мм',color=coral,fontweight='bold',size=9.4)
fig.savefig(O/'viz/ce.png',dpi=280);plt.close(fig)
t=[j for j in rows(O/'Баллы_H15.csv')if j['scenario']=='ho3'and j['method']=='H']
fig,axs=plt.subplots(1,2,figsize=(7.2,2.25))
fig.subplots_adjust(left=.066,bottom=.25,top=.815,right=.98,wspace=.16)
for a,key,title in zip(axs,['score15_R9','score15'],['H15 до уточнения  ·  58,8%','H15 с фазами № 61  ·  79,6%']):
 base(a,title,'Место в расчёте',[1,2,3,4,5,6,7])
 a.set_xticks([1,3,5,7,9,11,13,15,17]);a.set_xlim(.18,17.8);a.set_ylim(.55,7.54)
 a.axvspan(.5,2.5,color='#E2EFEB',lw=0,zorder=0)
 for z in t:
  y=num(z['Dmax']);above=[j for j in t if num(j[key])-num(z[key])>1e-7];tie=[j for j in t if abs(num(j[key])-num(z[key]))<=1e-7]
  xx=1+len(above)+(len(tie)-1)/2
  group=[j for j in tie if num(j['Dmax'])==y]
  xi=xx+(group.index(z)-(len(group)-1)/2)*.54
  a.scatter(xi,y,color=coral if y==7 else sea,s=61 if y==7 else 32,zorder=3,marker='D'if y==7 else 'o',edgecolors='white',lw=.55)
  if y==7:a.text(xi+.96,6.75,'№ '+str(int(xx)),color=coral,fontsize=9.5,weight='bold')
axs[0].set_ylabel('Dmax, мм')
fig.savefig(O/'viz/ho.png',dpi=280);plt.close(fig)
