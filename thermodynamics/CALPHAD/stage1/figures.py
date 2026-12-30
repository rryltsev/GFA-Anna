from pathlib import Path
import os,pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
os.chdir(Path(__file__).resolve().parent)
F=Path('figures');F.mkdir(exist_ok=True)
def read(f):return pd.read_csv('results/'+f+'.csv')
blue='#165879';green='#007867';gray='#687784';rust='#ac4127';purple='#6b4b94';black='#142632'
plt.rcParams.update({'figure.facecolor':'white','font.family':'DejaVu Sans','font.size':10,'axes.titleweight':'bold','axes.titlesize':11.5,'axes.labelsize':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#80919A','text.color':black,'xtick.color':black,'ytick.color':black,'axes.labelcolor':black,'legend.frameon':False,'axes.axisbelow':True,'axes.grid':True,'grid.color':'#e2e8eb','grid.linewidth':.7,'axes.unicode_minus':True})
def save(fig,title):
 fig.savefig(F/(title+'.png'),dpi=230,bbox_inches='tight',pad_inches=.07);plt.close(fig)
b=read('D1_binary');q=read('D2_paper52');w=read('W1998_full');ps=read('paired')
fig,aa=plt.subplots(1,3,figsize=(9,2.9),sharey=True)
for ax,(kind,v),ttl in zip(aa,sorted(b.groupby('pair_type')),['0 переходных','1 переходный','2 переходных']):
 for col,co,m,s,l in [('M',blue,'o',23,'Миедема, глава'),('MD',rust,'x',22,'Миедема, Deffrennes')]:
  ax.scatter(v.H,v[col]-v.H,color=co,alpha=.83,marker=m,s=s,lw=1.15,label=l)
 ax.set_title(ttl+' · '+str(len(v)));ax.axhline(0,lw=.8,color=black);ax.set_ylim(-29,56);ax.set_xlim(-76,20);ax.set_xticks([-60,-40,-20,0,20])
aa[0].set_ylabel('Отклонение, кДж/моль');aa[1].set_xlabel('Опорная энтальпия, кДж/моль')
fig.legend(*aa[0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.5,-.115))
fig.subplots_adjust(wspace=.08);save(fig,'D1_classes')
fig,aa=plt.subplots(1,2,figsize=(8.4,3.05),sharex=True,sharey=True)
for ax,method,txt in zip(aa,['C2_paper','RK'],['Бинарные функции статьи','LightGBM/RK']):
 for mask,m,c,n in [(q.exp=='yes','o',blue,'Опыт'),(q.exp!='yes','D',rust,'Иная опора')]:
  ax.scatter(q.H[mask],q['e_'+method][mask],c=c,s=24,alpha=.84,marker=m,label=n)
 ax.axhline(0,color=black,lw=.8);ax.set_title(txt);ax.set_xlabel('Опорная энтальпия, кДж/моль')
aa[0].set_ylabel('Отклонение, кДж/моль');aa[0].legend(loc='upper left',fontsize=9)
fig.subplots_adjust(wspace=.08);save(fig,'D2_fig7_residuals')
fig,axes=plt.subplots(2,2,figsize=(8.8,5.7),sharex='col',height_ratios=[1.5,1])
for j,(n,el,ttl) in enumerate([(3,'Zr','Cu₀․₄₅Al₀․₅₅ + Zr'),(5,'Al','Cu₀․₄₆Zr₀․₅₄ + Al')]):
 a,r=axes[:,j];s=w[(w.table==n)&w.use].sort_values(el)
 a.scatter(s[el],s.H,c=black,s=18,marker='o',zorder=5,label='Опыт')
 for k,color,ls,lbl,m in [('C2',gray,'--','C₂','.'),('RK',purple,':','RK','v'),('C2star',blue,'-.','C₂*','s'),('C3',rust,'-','C₃','o')]:
  x=w[(w.table==n)&(w.x_print>0)].sort_values('x_print')
  a.plot(x.x_print,x[k+'_nominal'],color=color,lw=2,ls=ls,label=lbl)
  r.scatter(s[el],s[k]-s.H,color=color,s=18 if m=='.' else 13,marker=m,alpha=.84)
 r.axhline(0,color=black,lw=.8);r.set_xlabel('Атомная доля '+el)
 for ax in [a,r]:ax.xaxis.set_major_locator(MultipleLocator(.1))
 a.set_title(ttl);a.set_ylim(-54,-10);r.set_ylim(-6,23)
axes[0,0].set_ylabel('ΔH, кДж/моль');axes[1,0].set_ylabel('Отклонение, кДж/моль')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=5,bbox_to_anchor=(.51,1.01),handlelength=3.0)
fig.subplots_adjust(hspace=.16,wspace=.14);save(fig,'Zhou_sections')
fig,ax=plt.subplots(figsize=(8.1,2.55))
for i,g in enumerate(['bin118','bin118_dT0.2']):
 sub=ps.loc[ps.group==g].set_index(['first','second'])
 for j,l in enumerate([('RK','C'),('G','C'),('G','RK'),('M','G')]):
  r=sub.loc[l];m=r.delta_equal
  ax.errorbar([m],[3-j+.16-i*.32],xerr=[[m-r.ci025],[r.ci975-m]],color=[blue,rust][i],marker='oD'[i],ms=5,capsize=3,lw=1.5,label=['13 систем','10 систем после отбора по T'][i] if j==0 else None)
ax.set_yticks(range(4),['Миедема − GRACE','GRACE − RK','GRACE − CALPHAD','RK − CALPHAD']);ax.set_ylim(-.47,3.5);ax.axvline(0,c=black,lw=1);ax.set_xlabel('Разность MAE по системам, кДж/моль');ax.legend(loc='upper center',bbox_to_anchor=(.5,1.31),ncol=2)
save(fig,'D3_paired')
