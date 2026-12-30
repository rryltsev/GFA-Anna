import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path.cwd()/'.mpl'))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
P=Path('reports')
A='#106a60';B='#ae5129';ink='#172e40'; grey='#526779'; bg='#ffffff'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':grey,'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':'#a2b8be','font.size':11,'figure.facecolor':bg,'axes.facecolor':bg})
colors={'dpa':B,'mat-pro-omat':A,'mat-flash':'#5484ac','mat-pro':'#637185','mat-flash-omat':'#879eb4'}
names={'mat-pro-omat':'HyFF Mat-Pro-OMat','mat-pro':'HyFF Mat-Pro','dpa':'DPA4-Neo','mat-flash-omat':'HyFF Mat-Flash-OMat','mat-flash':'HyFF Mat-Flash'}
def figures():
    a=pd.read_csv('results/frame_errors.csv')
    d=a[a.reference.str.endswith('_all')]
    fig,axs=plt.subplots(1,4,figsize=(12.8,4.25),sharey=True)
    fig.subplots_adjust(left=.07,bottom=.2,right=.98,top=.68,wspace=.14)
    fig.text(.032,.89,'Ошибка сил на четырёх траекториях нагрева Zr₄₆Cu₄₆Al₈',fontsize=17,weight='bold')
    fig.text(.032,.798,'На каждом шаге усреднён модуль ошибки по 450 компонентам силы',color=grey,fontsize=10.5)
    for i,ax in enumerate(axs):
        for m in ['dpa','mat-pro-omat']:
            g=d[(d.model==m)&(d.parent==i)]
            ax.plot(g.step,g.mae*1000,color=colors[m],lw=2,label=names[m])
        ax.set_title(f'История {i+1}',fontsize=11)
        ax.grid(axis='y',color='#dbe4e7',zorder=0)
        ax.set_xlim(1,57);ax.set_xticks([1,15,30,45,55]);ax.set_ylim(20,66)
        ax.tick_params(length=0,pad=5,labelsize=10)
    fig.legend(*axs[0].get_legend_handles_labels(),ncol=2,frameon=False,loc='upper right',bbox_to_anchor=(.988,.872),fontsize=10)
    axs[0].set_ylabel('MAE, мэВ/Å')
    fig.text(.525,.055,'Шаг AIMD внутри фрагмента, 1 шаг = 1 фс',ha='center',color=grey,fontsize=10.5)
    fig.savefig(P/'forces.png',dpi=170);plt.close(fig)
    q=pd.read_csv('results/scores.csv').query("reference=='nomad/cu46zr46al8' and Z==0 and subset=='all'").set_index('model')
    mm=pd.read_csv('results/modes.csv').query("rule=='pair8' and subset=='all'").pivot(index='model',columns='mode',values='mae')
    q=q.join(mm).loc[list(names)]
    fig,axs=plt.subplots(1,4,figsize=(13,4.7))
    fig.subplots_adjust(left=.2,bottom=.14,right=.98,top=.715,wspace=.22)
    fig.text(.028,.877,'Как меняется выбор модели в зависимости от величины',fontsize=17,weight='bold')
    fig.text(.028,.797,'24 одинаковых кадра Zr₄₆Cu₄₆Al₈. Чем короче полоса, тем меньше средняя абсолютная ошибка.',color=grey,fontsize=11)
    for i,(ax,k,t) in enumerate(zip(axs,['mae','offset','twist5','p_mae_GPa'],['Сила','Смещение','Закрутка','Давление'])):
        val=q[k].values*(1000 if i<3 else 1)
        ax.barh(range(len(names)),val,height=.46,color=list(map(colors.get,names)))
        ax.set_yticks(range(len(names)),labels=list(names.values()) if i==0 else ['']*len(names))
        ax.set_ylim(4.55,-.55)
        ax.set_xlim(0,178 if i<3 else .74)
        ax.set_xticks([0,50,100,150] if i<3 else [0,.2,.4,.6])
        if i==3:ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda x,pos:f'{x:g}'.replace('.',',')))
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e1e8ed')
        ax.tick_params(length=0,pad=6,labelsize=10)
        for j,v in enumerate(val):
            ax.annotate((f'{v:.1f}' if i<3 else f'{v:.3f}').replace('.',','),(v,j),xytext=(4,0),textcoords='offset points',va='center',size=10,weight='bold' if j==val.argmin() else 'normal')
        ax.set_title(t+(', мэВ/Å' if i<3 else ', ГПа'),fontsize=11.5,weight='bold')
    fig.savefig(P/'comparison.png',dpi=170);plt.close(fig)
if __name__=='__main__':figures()
