"""Feature gains after retraining under each mask. Requires Matplotlib and NumPy."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
HERE=Path(__file__).resolve().parent
with (HERE/'tables/paired.csv').open(encoding='utf8') as f:
    data={(r['case'],r['model'],r['metric']):float(r['gain']) for r in csv.DictReader(f)
          if r['mode']=='scenario' and r['weight']=='system'}
names={
    'all':'Все точки R9',
    'no_patent':'Патент Mg–Yb–Zn',
    'xrd':'Подпись XRD',
    'published':'Расхождение источников',
    'ten':'Оговорка о 10 мм',
    'boride':'Оговорка B–Co–W',
    'rounding':'Сумма 100,1 ат.%',
    'ho_range':'Ho = 50 ат.%',
    'ho_all':'Ho < 55 ат.%',
    'union':'Совместно (Ho = 50)',
    'union_no_patent':'То же + патент',
    'combined':'Совместно (Ho < 55)',
    'combined_no_patent':'То же + патент'
}
controls=['BP','BPW','BPfixed','BPpad','BPmin','base']
ink='#19324a'
dark='#355268'
cmap=LinearSegmentedColormap.from_list('balance',['#a84918','#f2c6ab','#fbfbf8','#a3d7d7','#00676f'])
fig,axes=plt.subplots(1,3,figsize=(15,8.1))
fig.subplots_adjust(left=.177,right=.983,bottom=.125,top=.729,wspace=.095)
fig.text(.027,.924,'Что дают три признака H при изменении выборки',fontsize=20,weight='bold',color=ink)
fig.text(.027,.868,'Выигрыш BPH относительно леса из заголовка столбца. Все модели переобучены на одинаковых разбиениях. У систем равный вес.',fontsize=11.5,color=dark)
fig.text(.027,.754,'Исключение',fontsize=11.3,color=ink,weight='bold')
for j,(ax,k,label,scale,digits) in enumerate(zip(axes,['C','best2','mae'],['Прирост C, п. п.','Прирост лучшего D из двух, мм','Снижение MAE, мм'],[100,1,1],[1,2,3])):
    z=np.array([[data[c,'RF_'+m,k]*scale for m in controls] for c in names])
    bound=np.max(np.abs(z))
    ax.imshow(z,aspect='auto',cmap=cmap,vmin=-bound,vmax=bound)
    ax.set_yticks(range(len(names)),list(names.values()) if j==0 else ['']*len(names))
    ax.set_xticks(range(len(controls)),controls)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=7,labelcolor=dark,labelsize=9.1)
    ax.tick_params(axis='y',labelsize=10.5)
    ax.set_title(label,color=ink,weight='bold',fontsize=12,pad=14)
    for i,row in enumerate(z):
        for h,x in enumerate(row):
            t=f'{x:.{digits}f}'.replace('.',',') if round(x,digits) else '0'
            ax.text(h,i,t,ha='center',va='center',fontsize=8.9,color='white' if abs(x)>bound*.78 else ink)
    for v in (.5,8.5,10.5):ax.axhline(v,color='white',lw=2)
    for sp in ax.spines.values():sp.set_visible(False)
fig.text(.027,.065,'Бирюзовый — выигрыш BPH',color='#00676f',weight='bold',fontsize=11.2)
fig.text(.306,.065,'Оранжевый — проигрыш BPH',color='#a84918',weight='bold',fontsize=11.2)
fig.text(.61,.065,'Среднее десяти троек. У каждого показателя своя шкала.',color=dark,fontsize=10.4)
fig.savefig(HERE/'gains.png',dpi=145)
