"""Optional plotting step for the nine R9 specimens. Requires matplotlib."""
import csv
from pathlib import Path
from statistics import fmean
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
D=Path(__file__).resolve().parent
with (D/'tables/high_points.csv').open(encoding='utf8') as f:
    rows=[r for r in csv.DictReader(f) if r['field']=='pred_mm' and r['variant']=='strict']
by={}
for r in rows:by.setdefault(r['obs_id'],{})[r['model_id']]=float(r['prediction'])
items=sorted((r for r in rows if r['model_id']=='H'),key=lambda r:(r['system'],-float(r['measured_mm']),r['formula']))
assert len(items)==9 and all(len(p)==73 for p in by.values())
ink,muted,teal,orange,accent='#142f44','#506978','#007e76','#bf5220','#6954af'
fig,ax=plt.subplots(figsize=(11.6,6.3),facecolor='white')
fig.subplots_adjust(left=.235,right=.967,bottom=.17,top=.80)
fig.text(.034,.92,'Девять составов с измеренным диаметром от 5 мм',weight='bold',fontsize=19,color=ink)
fig.text(.034,.862,'R9   /   Перенос на новую систему   /   Все 73 полных варианта с прогнозом диаметра',color=muted,fontsize=11.4)
ax.set_xlim(0,10.75)
ax.set_ylim(-.61,8.6)
ax.set_yticks([])
ax.xaxis.set_major_locator(MultipleLocator(1))
ax.tick_params(axis='x',colors=muted,labelsize=10,length=0,pad=6)
ax.set_axisbelow(True)
ax.grid(axis='x',color='#e6ecf0',linewidth=.8)
for s in ax.spines.values():s.set_visible(False)
ax.axvspan(5,10.75,alpha=.6,facecolor='#e9f4f3',zorder=-1)
ax.axvline(5,linestyle=(0,(3,3)),color=teal,lw=1)
ax.axhline(4.5,color='#b7c6cf',linewidth=.8,xmin=-.25,xmax=1,clip_on=False)
grey='#bacbd6'
for k,r in enumerate(items):
    y=8-k
    p=by[r['obs_id']]
    ax.text(-.25,y,r['formula'],va='center',ha='right',fontsize=10.6,color=ink)
    ax.plot([min(p.values()),max(p.values())],[y,y],lw=5,solid_capstyle='round',color=grey)
    for name,marker,color,dy in [('H','o',accent,.075),('D05_Ward','s',orange,-.075)]:
        ax.scatter([p[name]],[y+dy],s=50,marker=marker,edgecolors='white',lw=.75,color=color,zorder=3)
    t=float(r['measured_mm'])
    ax.scatter(t,y,s=53,color=teal,marker='D',zorder=3)
    ax.text(t+.19,y,str(int(t)),va='center',ha='left',fontsize=10,color=teal,weight='bold')
for label,y in [('Al–Co–Ho',6.5),('Ce–Cu–Ga',2)]:
    ax.text(-2.65,y,label,ha='center',va='center',rotation=90,color=muted,fontsize=10,weight='bold')
handles=[Line2D([0],[0],color=grey,lw=5,label='Размах 73 прогнозов')]
for color,marker,label in [(accent,'o','H'),(orange,'s','Ward'),(teal,'D','Измерение')]:
    handles.append(Line2D([0],[0],linestyle='',marker=marker,color=color,markersize=7,label=label))
fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.028,.015),ncol=4,frameon=False,fontsize=10.5,labelcolor=ink)
fig.text(.959,.042,'Критический диаметр, мм',fontsize=10.5,color=muted,ha='right')
fig.savefig(D/'high.png',dpi=160)
