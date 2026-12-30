"""Series-averaged concordance and error for each system."""
from dataio import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
out=P(sys.argv[1])
u=read(out/'by_system.csv').query("variant=='strict'")
keys=['H','Z22_CNN','M11_XGB','PHS_Gallego_gate']
s=sorted(read(out/'labels.csv').system.unique())
colors=['#143852','#C04C21','#007F7C','#705790']
titles=['H','Zhang · CNN','He · XGBoost','PHS · 0,9–1,0']
h=max(3.2,.52*len(s)+1.55)
fig,ax=plt.subplots(1,2,figsize=(11.8,h),dpi=190,sharey=True)
for a,metric,lab in zip(ax,['C','mae'],['Доля верных пар, %','Средняя абсолютная ошибка, мм']):
    for i in range(0,len(s),2):a.axhspan(i-.5,i+.5,color='#eef4f6',zorder=0)
    for j,(k,shape,c) in enumerate(zip(keys,['o','D','s','^'],colors)):
        v=u[u.model_id==k].set_index('system').reindex(s)[metric].values
        a.scatter(v*(100 if metric=='C'else 1),np.arange(len(s))+(j-1.5)*.185,
            color=c,s=40,marker=shape,edgecolor='white',lw=.5,zorder=3)
    a.set_yticks(np.arange(len(s)),[k.replace('-','–') for k in s])
    a.set_ylim(len(s)-.48,-.52)
    a.set_title(lab,fontsize=14,fontweight='bold',color=colors[0],loc='left',pad=11)
    a.grid(axis='x',lw=.55,c='#bbcbd3',zorder=1)
    a.spines[:].set_visible(False)
    a.tick_params(length=0,labelsize=12,colors=colors[0],pad=6)
    if metric=='C':
        a.axvline(50,lw=1.25,ls='--',color='#617985')
        a.set_xticks([0,25,50,75,100]);a.set_xlim(-2,102)
    else:a.set_xlim(left=-.025*a.get_xlim()[1])
handles=[Line2D([],[],marker=k,ms=8,color=c,ls='',label=l)for k,c,l in zip('oDs^',colors,titles)]
fig.legend(handles=handles,ncol=4,loc='lower center',frameon=False,fontsize=12,labelcolor=colors[0],handletextpad=.23)
fig.subplots_adjust(left=.132,right=.974,top=1-.49/h,bottom=.86/h,wspace=.13)
fig.savefig(out/'systems.png',facecolor='white',bbox_inches='tight',pad_inches=.085)
plt.close(fig)
