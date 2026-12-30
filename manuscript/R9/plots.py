from pathlib import Path
import csv, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Polygon
d=Path(__file__).parent
p=d.resolve().parents[1]/'gfa_r9'
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
lab=read('results/labels')
a={(r['model_id'],r['obs_id']):r for r in read('all_rounds/predictions') if r['variant']=='strict'}
s=read('synthesis/tables/systems')
mm={r['model_id']:r for r in read('all_rounds/summary') if r['variant']=='strict'}
Y=np.array([float(r['low']) for r in lab])
sy=np.array([r['system'] for r in lab])
models=['H','D05_Ward','delta','D20_multi']
titles=['H','Ward','δ','D20_multi']
colors=['#1762a2','#b52a23','#00816b','#6b4392']
styles=['o','s','^','D']
X={m:np.array([float(a[m,r['obs_id']]['pred_mm']) for r in lab]) for m in models}
for m in models:
 assert abs(np.mean([np.mean(abs(Y[sy==r['system']]-X[m][sy==r['system']])) for r in s])-float(mm[m]['mae']))<1.e-9
mpl.rcParams.update({'font.family':'Times New Roman','font.size':10.6,'mathtext.fontset':'stix','xtick.direction':'in','ytick.direction':'in','axes.linewidth':.7,'legend.frameon':False,'axes.axisbelow':True,'lines.linewidth':1.15})
def fmt(x,k=None):return f'{x:g}'.replace('.',',').replace('-','−')
def save(f,k):
 f.savefig(d/(k+'.png'),dpi=410,facecolor='white')
 f.savefig(d/(k+'-test.png'),dpi=111,facecolor='white');plt.close(f)
def grid(ax,axis='both'):
 ax.grid(color='#d8d8d8',lw=.48,axis=axis)
 ax.yaxis.set_major_formatter(FuncFormatter(fmt));ax.xaxis.set_major_formatter(FuncFormatter(fmt))
f,axs=plt.subplots(2,2,figsize=(6.6,6.65),sharex=True,sharey=True)
f.subplots_adjust(left=.092,right=.993,top=.988,bottom=.151,hspace=.055,wspace=.04)
for i,(m,ax) in enumerate(zip(models,axs.flat)):
 grid(ax)
 ax.plot([0,10.4],[0,10.4],c='black',lw=.85)
 for axis in (ax.axvline,ax.axhline):axis(5,color='#666666',ls=(0,(4,3)),lw=.8)
 for name,mk,col in [('прочие','o','#274b76'),('Al–Co–Ho','^','#147b55'),('Ce–Cu–Ga','s','#bf3a1a')]:
  ids=sy==name.replace('–','-') if name!='прочие' else ~np.isin(sy,['Al-Co-Ho','Ce-Cu-Ga'])
  ax.scatter(Y[ids],X[m][ids],marker=mk,s=17 if name=='прочие' else 26,c=col,alpha=.65 if name=='прочие' else .87,edgecolor='white',linewidth=.35,label=name,zorder=3)
 ax.set(xlim=(0,10.5),ylim=(0,10.5),xticks=range(0,11,2),yticks=range(0,11,2),aspect='equal')
 ax.text(.046,.936,'абвг'[i]+')  '+titles[i],transform=ax.transAxes,va='center',fontsize=11.8)
 ax.text(.046,.835,'MAE = '+f"{float(mm[m]['mae']):.3f}".replace('.',',')+' мм',transform=ax.transAxes)
f.text(.015,.565,r'Расчетное значение $D_{\rm max}$, мм',rotation=90,va='center')
f.text(.54,.079,r'Экспериментальное значение $D_{\rm max}$, мм',ha='center')
f.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=3,handletextpad=.22,borderaxespad=.28)
save(f,'parity')
j=np.flatnonzero(sy=='Ce-Cu-Ga');g=np.array([float(r['x3'])*100 for r in lab]);j=j[np.argsort(g[j])]
assert np.allclose(g[j],[4,6,8,10,11,12,13,15])
f,axs=plt.subplots(2,1,figsize=(6.6,4.36),sharex=True,gridspec_kw={'height_ratios':[.87,1.25]})
f.subplots_adjust(left=.123,right=.98,bottom=.213,top=.977,hspace=.099)
for i,ax in enumerate(axs):
 grid(ax);ax.set_xticks([4,6,8,10,11,12,13,15]);ax.set_xlim(3.6,15.6)
 ax.text(.025,.88,'аб'[i]+')',transform=ax.transAxes,ha='left',va='center',fontsize=12)
 ax.axvspan(6,10,color='#ebe8de',zorder=-3)
axs[0].plot(g[j],Y[j],'-o',color='black',mfc='white',ms=5.5)
axs[0].set(ylim=(0,11.3),yticks=[0,2,4,6,8,10])
for i,m in enumerate(models):
 axs[1].plot(g[j],X[m][j],color=colors[i],marker=styles[i],ls=['-','--','-.',':'][i],ms=4.5,label=titles[i])
axs[1].set(ylim=(1.2,2.19),yticks=[1.2,1.4,1.6,1.8,2])
f.text(.023,.586,r'$D_{\rm max}$, мм',va='center',rotation=90,fontsize=11)
axs[1].set_xlabel('Содержание Ga, ат. %',labelpad=1)
f.legend(*axs[1].get_legend_handles_labels(),loc='lower center',ncol=4,handletextpad=.4,borderaxespad=.08,columnspacing=1.6)
save(f,'ce')
f,axs=plt.subplots(1,2,figsize=(6.6,3.61),sharey=True)
f.subplots_adjust(left=.162,right=.984,bottom=.257,top=.955,wspace=.117)
for i,ax in enumerate(axs):
 for k,r in enumerate(s):
  ax.axhspan(k-.49,k+.49,color='#f3f3f3' if k%2==0 else 'white',zorder=-5)
 ax.set_yticks(range(9),[r['system'].replace('-','–') for r in s],fontsize=9.4)
 ax.tick_params(axis='y',length=0)
 ax.grid(axis='x',color='#c4c4c4',lw=.45)
 for t,m in enumerate(models):
  v=[float(r[m+('_mae' if i==0 else '_best2')])-(0 if i==0 else float(r['Random_best2'])) for r in s]
  ax.scatter(v,np.arange(9)+(t-1.5)*.186,marker=styles[t],s=19,facecolors=colors[t],edgecolors='none',label=titles[t],zorder=5)
 ax.set_ylim(8.55,-.55);ax.set_xlabel(['MAE, мм',r'$D(2)-D_{\rm случ}(2)$, мм'][i],labelpad=1)
 ax.set_title('аб'[i]+')',pad=2,fontsize=11)
axs[0].set(xlim=(-.18,6.7),xticks=[0,1,2,3,4,5,6]);axs[1].set(xlim=(-6.18,3.36),xticks=[-6,-4,-2,0,2]);axs[1].axvline(0,color='k',lw=.8)
f.legend(*axs[1].get_legend_handles_labels(),loc='lower center',ncol=4,handletextpad=.1,borderaxespad=.03)
save(f,'systems')
f,axs=plt.subplots(1,2,figsize=(6.6,3.49))
f.subplots_adjust(left=.015,right=.985,bottom=.17,top=.98,wspace=.095)
def xy(z):return z[:,1]+.5*z[:,2],np.sqrt(.75)*z[:,2]
for i,(name,ax) in enumerate(zip(['Al-Co-Ho','Ce-Cu-Ga'],axs)):
 ax.set_aspect('equal');ax.axis('off');ax.set(xlim=(-.054,1.054),ylim=(-.086,.995))
 cs=np.array([[float(r[k]) for k in ('x1','x2','x3')]for r in read('spatial/inputs/centres') if r['system']==name and r['model_id']=='H'])
 rad=next(float(r['radius_atpct'])/100 for r in read('spatial/tables/geometry') if r['system']==name and r['model_id']=='H' and r['q']=='0.2' and r['cells']=='40000')
 pol=Polygon(np.transpose(xy(np.eye(3))),fc='white',ec='none');ax.add_patch(pol)
 for c in cs:
  a0=np.arange(6)*np.pi/3
  x,y=xy(c.reshape(1,3))
  h=Polygon(np.array([x+rad*np.cos(a0),y+rad*np.sin(a0)]).T,fc='#bedeee',ec='#226897',lw=.9)
  ax.add_patch(h);h.set_clip_path(pol)
 for j0 in range(3):
  for num in (.2,.4,.6,.8):
   line=np.roll(np.array([[num,1-num,0],[num,0,1-num]]),j0,axis=1)
   ax.plot(*xy(line),color='#999999',lw=.38,ls='--')
 ax.add_patch(Polygon(np.transpose(xy(np.eye(3))),fc='none',ec='k',lw=.9))
 ax.scatter(*xy(cs),c='#0e436d',s=51,marker='+',lw=1.4,zorder=8,label='Центры H')
 ids=np.where(sy==name)[0]
 coord=np.array([[float(lab[n][k]) for k in ['x1','x2','x3']]for n in ids])
 assert np.all((np.min(np.max(abs(coord[:,None,:]-cs),axis=2),axis=1)<=rad)==(i==0))
 for kind,mk,col,txt in [(False,'o','black',r'$D_{\rm max}<5$ мм'),(True,'^','#c43613',r'$D_{\rm max}\geqslant5$ мм')]:
  q=coord[(Y[ids]>=5)==kind]
  ax.scatter(*xy(q),s=22 if kind else 13,marker=mk,facecolor=col if kind else 'white',edgecolor=col,lw=.8,zorder=6,label=txt)
 for (x,y),t in zip([(0,-.045),(1,-.045),(.5,.92)],name.split('-')):ax.text(x,y,t,ha='center',va='center',fontsize=11)
 ax.text(.03,.865,'аб'[i]+')',fontsize=12)
 for val in (20,40,60,80):
  ax.text(val/100,-.047,str(val),ha='center',va='center',fontsize=8.7)
f.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,handletextpad=.14,borderaxespad=.38)
save(f,'zones')
rows=[r for r in read('filter/results/paired') if r['second']=='D05_Ward']
f,axs=plt.subplots(1,2,figsize=(6.6,2.96))
f.subplots_adjust(left=.09,right=.98,bottom=.316,top=.862,wspace=.275)
for i,ax in enumerate(axs):
 grid(ax)
 for j1,k in enumerate(['H_','random_']):
  vals=[float(r[k+('best2_mm' if i==0 else 'hit2')])*(1 if i==0 else 100) for r in rows]
  ax.plot(range(len(vals)),vals,color=colors[j1],marker=styles[j1],ms=4.9,ls='--' if j1 else '-',mfc='white' if j1 else colors[j1],label=['Отбор по H','Случайный отбор'][j1])
 ax.set_xticks(range(len(vals)),[r['pct'] for r in rows])
 ax.set_title(['а)   '+r'$D(2)$, мм','б)   Hit@2, %'][i],fontsize=11)
axs[0].set(ylim=(2.56,3.02),yticks=[2.6,2.7,2.8,2.9,3]);axs[1].set(ylim=(26,46),yticks=[28,32,36,40,44])
f.text(.535,.156,'Заданная доля составов, %',ha='center')
f.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=2,handletextpad=.46,borderaxespad=.08)
save(f,'filter')
