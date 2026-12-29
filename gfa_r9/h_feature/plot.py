"""Paired seed variation, distinct from uncertainty due to which systems were sampled."""
from pathlib import Path
import csv
from statistics import fmean
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

here=Path(__file__).resolve().parent
with (here/'tables/runs.csv').open(encoding='utf8') as h:
    rows={(r['variant'],r['model'],r['kind'],int(r['rep'])):r for r in csv.DictReader(h) if r['weight']=='system'}
fig,axes=plt.subplots(1,3,figsize=(12.6,5.25))
fig.subplots_adjust(left=.155,right=.975,bottom=.23,top=.72,wspace=.21)
fig.text(.038,.913,'Что меняют расстояния H в случайном лесе',fontsize=18,weight='bold',color='#162f47')
fig.text(.038,.84,'Разность относительно каждого контроля, среднее по девяти системам. Правее нуля — лучше для RF_BPH.',fontsize=11,color='#385168')
for j,(ax,k,title,mult) in enumerate(zip(axes,['C','best2','mae'],['Согласованность C, п. п.','Лучший из двух, мм','Снижение MAE, мм'],[100,1,-1])):
    maxabs=0
    for i,(v,m) in enumerate((v,m) for v in ('strict','blocked') for m in ('RF_BP','RF_BPfixed')):
        color='#087a77' if i<2 else '#9a4d1b'
        def delta(kind,t):
            return mult*(float(rows[v,'RF_BPH',kind,t][k])-float(rows[v,m,kind,t][k]))
        vals=[delta('triple',t) for t in range(1,11)]
        orig=delta('original',0)
        maxabs=max(maxabs,abs(orig),max(map(abs,vals)))
        ax.scatter(vals,[i+(t-4.5)*.048 for t in range(10)],s=21,c=color,alpha=.42,edgecolors='none',zorder=3)
        ax.scatter(orig,i-.16,s=58,marker='D',lw=1.4,facecolor='white',edgecolors='#263c51',zorder=4)
        ax.scatter(fmean(vals),i+.12,s=80,c=color,edgecolor='white',lw=1,zorder=5)
    ax.axvline(0,color='#61758b',lw=1.15)
    ax.axhline(1.5,color='#d6dfe6',lw=1)
    ax.set_title(title,pad=12,color='#162f47',fontsize=11,weight='bold')
    ax.set_xlim(-maxabs*1.16,maxabs*1.16)
    ax.set_ylim(3.53,-.53)
    ax.set_yticks(range(4),['strict · BP','strict · BPfixed','blocked · BP','blocked · BPfixed'] if not j else ['']*4)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:format(x,'.3g').replace('.',',')))
    ax.locator_params(axis='x',nbins=5)
    ax.grid(axis='x',lw=.65,color='#e3e9ee')
    ax.tick_params(length=0,pad=7,labelcolor='#385168',labelsize=10)
    for sp in ax.spines.values():sp.set_visible(False)
legend=[Line2D([],[],marker=m,ls='',markersize=n,markerfacecolor=fc,markeredgecolor=ec,label=t)
        for m,n,fc,ec,t in [('o',5,'#8ba5b8','none','Одна из десяти новых троек'),
        ('o',9,'#263c51','white','Среднее новых троек'),('D',7,'white','#263c51','Исходная тройка LIT01')]]
fig.legend(handles=legend,ncol=3,loc='lower center',bbox_to_anchor=(.52,.035),frameon=False,fontsize=10)
fig.savefig(here/'paired.png',dpi=155)
