"""Rebuild support.png with Matplotlib from the verified summaries."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

base=Path(__file__).resolve().parent
def read(k):
    with (base/'tables'/(k+'.csv')).open(encoding='utf-8') as f:
        return [a for a in csv.DictReader(f) if a['variant']=='strict']
x=sorted([r for r in read('support') if r['pool']=='diameter'],key=lambda r:float(r['nearest']))
err={(r['model'],r['system']):float(r['delta_median']) for r in read('errors')}
ink='#193347';grey='#476175';warm='#b85428';blue='#24678e';green='#088479'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':ink})
fig,(a,b)=plt.subplots(1,2,figsize=(11.4,6.7),gridspec_kw={'width_ratios':[1.12,1]})
fig.subplots_adjust(left=.144,right=.96,top=.765,bottom=.20,wspace=.13)
fig.text(.048,.93,'Химическая близость и точность прогноза Dmax',fontsize=19,weight='bold')
fig.text(.049,.876,'R9   /   strict      •      120 составов      •      9 систем      •      7 групп источников',color=grey)
for ax,title in ((a,'Расстояние до обучения, ат. %'),(b,'Разность MAE относительно Median, мм')):
    ax.set_title(title,loc='left',pad=13,fontsize=12,weight='bold',color=ink)
    ax.spines[:].set_visible(False)
    ax.set_ylim(8.6,-.6);ax.tick_params(length=0,pad=7)
    ax.grid(axis='x',color='#dce6e9',linewidth=.75);ax.set_axisbelow(True)
    for i,r in enumerate(x):
        if i%2==0:ax.axhspan(i-.49,i+.49,color='#f1f5f7',zorder=-1)
a.set_yticks(range(9),[r['system']+(' *' if int(r['ge5']) else '') for r in x])
b.set_yticks([])
a.set_xlim(-3,103);a.set_xticks(range(0,101,20))
b.set_xlim(-.74,1.04);b.set_xticks([-.6,-.3,0,.3,.6,.9])
b.xaxis.set_major_formatter(FuncFormatter(lambda n,_:format(n,'g').replace('.',',')))
b.axvline(0,color=ink,lw=1.1)
for i,r in enumerate(x):
    u,v=100*float(r['nearest']),100*float(r['next_source'])
    a.plot([u,v],[i,i],color='#96afb9',linewidth=2.2)
    a.scatter(u,i,s=65,color=green,zorder=4, label='Ближайший источник' if i==0 else '')
    a.scatter(v,i,s=55,edgecolor=grey,facecolor='white',linewidth=1.5,zorder=3,label='Второй источник' if i==0 else '')
    for m,dy,c,mk,l in [('D05_Ward',-.13,blue,'o','Ward'),('H',.13,warm,'D','H')]:
        z=err[m,r['system']]
        b.plot([0,z],[i+dy]*2,color=c,lw=1.7)
        b.scatter(z,i+dy,s=39,marker=mk,color=c,zorder=4,label=l if i==0 else '')
for ax in [a,b]:
    ax.legend(loc='upper left',bbox_to_anchor=(-.037,-.103),ncol=2,frameon=False,fontsize=10,handletextpad=.3)
fig.text(.048,.036,'* В системе есть Dmax ≥ 5 мм. Слева — средние по составам. Отрицательная разность означает меньшую ошибку.',fontsize=10,color=grey)
fig.savefig(base/'support.png',dpi=150,facecolor='white')
