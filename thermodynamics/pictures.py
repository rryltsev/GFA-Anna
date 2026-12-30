import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import pandas as pd,numpy as np
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,'text.color':'#1b3038'})
d=pd.read_csv("CALPHAD/summary.csv").iloc[:13].sort_values('MAE_Miedema',ascending=False)
labels=d.system.str.replace('-','–')+'  ('+d.n.astype(str)+')'
fig,ax=plt.subplots(figsize=(8.3,4.95));fig.subplots_adjust(left=.228,bottom=.16,top=.892,right=.965)
ax.set_ylim(12.5,-.5);ax.set_yticks(np.arange(len(d)),labels)
for k in range(0,len(d),2):ax.axhspan(k-.5,k+.5,color='#f2f5f6',zorder=-1)
for m,k,l,c in [('Miedema','s','Миедема','#b04b20'),('GRACE','D','GRACE','#315885'),('CALPHAD','o','CALPHAD','#057769')]:
 ax.scatter(d['MAE_'+m],np.arange(len(d)),s=60,c=c,marker=k,label=l,edgecolor='white',linewidth=.7,zorder=3)
ax.set_xlim(-.15,13);ax.tick_params(length=0,pad=6);ax.legend(loc='lower center',bbox_to_anchor=(.4,.986),ncol=3,frameon=False)
ax.set_xlabel('Средняя абсолютная ошибка, кДж/моль атомов',labelpad=7);ax.grid(axis='x',lw=.5,c='#d6dddf')
fig.savefig('output/calp.png',dpi=320)
dd=pd.read_csv('output/bootstrap.csv');dd=dd[dd.test=='as_printed']
fig,ax=plt.subplots(figsize=(8.3,3.45));fig.subplots_adjust(left=.323,bottom=.238,top=.885,right=.965)
ax.axvline(0,lw=1.2,color='#505050')
labels=[]
for i,t in enumerate(['FORM','BIN','TERN']):
 for j,w in enumerate(['point','system']):
  v=dd[(dd.block==t)&(dd.weight==w)].iloc[0];y=2*i+j;c=['#315885','#b04b20'][j]
  labels.append(['Кристаллы','Бинарные','Тройные'][i]+', по '+['точкам','системам'][j])
  ax.plot([v.lo,v.hi],[y,y],color=c,lw=2);ax.scatter(v.G_minus_M,y,s=64,facecolor=c,edgecolor='white',linewidth=.8,zorder=4)
ax.set_ylim(5.55,-.55);ax.set_xlim(-8.1,3.3);ax.set_yticks(range(6),labels);ax.tick_params(length=0,pad=5);ax.grid(axis='x',lw=.4,c='#d5dddd');ax.set_xlabel('MAE GRACE − MAE Миедемы, кДж/моль атомов',labelpad=7)
ax.text(.10,1.05,'Меньше ошибка GRACE',transform=ax.transAxes,fontsize=10);ax.text(.755,1.05,'Лучше Миедема',transform=ax.transAxes,fontsize=10)
fig.savefig('output/boot.png',dpi=320)
