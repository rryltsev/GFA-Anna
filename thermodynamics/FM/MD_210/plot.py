from pathlib import Path
import csv,numpy as np, matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator,FixedLocator
v=list(csv.DictReader((Path(__file__).resolve().parent/'tables/test_210.csv').open(encoding='utf-8-sig')))
fig,ax=plt.subplots(figsize=(8.2,2.52))
navy='#193B50';teal='#057E7C';gold='#C76523'
fig.subplots_adjust(left=.155,bottom=.26,right=.98,top=.83)
for i,el in enumerate(['Al','Cu']):
 for j,(k,c,l) in enumerate([('mid',teal,'Середина шага'),('end',gold,'Конец шага')]):
  x=np.array([float(a[k+'_err_atpct'])for a in v if a['base']==el])
  y=1-i+np.random.default_rng(i*10+j).uniform(-.235,.235,len(x))
  ax.scatter(x,y,s=14,color=c,alpha=.76,lw=.1,edgecolors='white',label=l if i==0 else None,zorder=4)
ax.set_xscale('log');ax.set_xlim(4.e-6,4);ax.set_ylim(-.46,1.46)
ax.axvspan(.01287427,.04339224,color='#E4EAEF',zorder=-1)
ax.axhline(.5,c='#d2dfe2',lw=.7)
ax.set_xticks([.00001,.0001,.001,.01,.1,1,3],['0,00001','0,0001','0,001','0,01','0,1','1','3'])
ax.xaxis.set_minor_locator(NullLocator())
ax.set_yticks([1,0],['Al–Ni–Zr','Cu–Ni–Zr'])
ax.tick_params(axis='both',length=0,labelsize=10,colors=navy,pad=6)
ax.grid(axis='x',color='#dce6e7',lw=.8);ax.set_axisbelow(True)
ax.spines[:].set_visible(False)
ax.set_xlabel('Абсолютное отклонение от табличной доли, ат.%  ·  логарифмическая шкала',fontsize=9.8,labelpad=6,color=navy)
ax.legend(loc='lower center',bbox_to_anchor=(.46,1.0),fontsize=10.6,frameon=False,ncol=2,markerscale=1.7,handletextpad=.15,columnspacing=3.8,labelcolor=navy)
fig.savefig(Path(__file__).resolve().parent/'deviation.png',dpi=250)
