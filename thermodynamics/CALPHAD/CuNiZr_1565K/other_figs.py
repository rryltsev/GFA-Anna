from plots import *
def fl(v,d=1):return f"{v:.{d}f}".replace(".",",")
from matplotlib.ticker import MultipleLocator
def output(fig,f):
 for e in ['png','pdf']:fig.savefig(out/(f+'.'+e),dpi=202)
 plt.close(fig)
def valplot():
 pts=read('results/figure6_checks.csv')
 mat=read('results/figure6_summary.csv')
 fig=plt.figure(figsize=(11.4,5.08))
 fig.text(.035,.912,'Как знак параметра Cu–Ni влияет на поле жидкости',weight='bold',size=18.4)
 fig.text(.036,.852,'1020 °C   /   Сопоставление с рис. 6 Hermana и соавт.   /   Шаг 1 ат.% по Cu и Ni',color=muted,size=11)
 for i,m in enumerate('AP'):
  ax=fig.add_axes([.032+.481*i,.127,.45,.588])
  ax.set_xlim(-.11,1.11);ax.set_ylim(-.089,.988);ax.set_aspect('equal');ax.axis('off')
  ax.fill([0,1,.5],[0,0,H],color='#edeff2')
  x,y=xy(np.array([int(r['Ni_atpct'])for r in pts])/100,np.array([int(r['Cu_atpct'])for r in pts])/100)
  z=np.array([int(r[m])+2*int(r['liquid_region']) for r in pts])
  for k,c in [(1,orange),(2,violet),(3,teal)]:
   ax.scatter(x[z==k],y[z==k],s=5,marker='h',linewidths=0,color=c)
  ax.plot([0,1,.5,0],[0,0,H,0],lw=1.25,c=navy)
  for u in [.2,.4,.6,.8]:
   ax.plot([u/2,1-u/2],[H*u]*2,c='#667d84',lw=.44,alpha=.38)
   ax.text(u,-.048,str(round(100*u)),size=8,ha='center',va='center')
   ax.text(u*.5-.018,H*u,str(round(100*u)),size=8,ha='right',va='center')
  for x,y,t in [(-.047,-.032,'Zr'),(1.04,-.032,'Cu'),(.5,.928,'Ni')]:ax.text(x,y,t,ha='center',va='center',size=11,weight='bold')
  a=mat[i*2];ax.set_title(('A   •   an Mey' if i==0 else 'P   •   Таблица 3')+'     /     IoU '+fl(100*float(a['IoU']))+' %',weight='bold',size=12,pad=10)
 fig.legend(handles=[Patch(color=c,label=t)for c,t in [(teal,'L на рисунке и в расчёте'),(orange,'L только в расчёте'),(violet,'L только на рисунке'),('#dce0e6','Остальные области')]],ncol=4,loc='lower center',frameon=False,bbox_to_anchor=(.5,.012),fontsize=10.2,handlelength=1.35,columnspacing=1.55)
 output(fig,'fig6_test')
def cutsplot(data):
 fig,axs=plt.subplots(2,1,figsize=(11.6,5.8),sharex=True,gridspec_kw={'height_ratios':[1.4,1]})
 fig.subplots_adjust(top=.813,bottom=.206,left=.12,right=.971,hspace=.48)
 fig.text(.033,.916,'Сколько жидкости остаётся в равновесии',weight='bold',size=18.5)
 fig.text(.035,.856,'Линии рассчитаны на номинальных разрезах. Точки показаны при температуре конкретного опыта.',size=11,color=muted)
 d=read('results/cuts.csv')
 for i,(ax,q,T) in enumerate(zip(axs,[.64,.36],[1568,1566])):
  ax.set_title(f'q = {fl(q,2)}   •   '+('Опыты 1–3'if not i else 'Опыт 4'),loc='left',size=11.5,fontweight='bold',pad=6)
  for t,c,lw in [(T,'#a9412f',2.7),(1565,teal,1.45)]:
   r=[v for v in d if v['model']=='A' and int(v['T'])==t and float(v['q'])==q]
   x=np.array([float(v['xCu'])for v in r])*100;y=np.array([float(v['liquid'])for v in r])*100
   if t==1565:ax.fill_between(x,0,y,color=light,alpha=.65)
   ax.plot(x,y,c=c,ls='--'if t==1565 else '-',lw=lw)
  for run,c,m in zip(range(1,5),[navy,'#7740a0','#ae481f',navy],['o','s','D','o']):
   a=[v for v in data if v['series']==run and v['q']==q]
   ax.scatter([100*v['xCu']for v in a],[100*v['fL']for v in a],marker=m,color=c,s=27,edgecolor='white',lw=.57,zorder=4)
  ax.spines[['top','right']].set_visible(False);ax.set_xlim(0,100);ax.set_ylim(-6,109);ax.set_yticks([0,50,100])
  ax.xaxis.set_major_locator(MultipleLocator(10));ax.set_axisbelow(True);ax.grid(axis='x',c='#c4d4dc',lw=.55)
  ax.set_ylabel('Доля L, %',size=10)
  if i==0:ax.text(29,42,'Без жидкости',ha='center',size=10,color=muted)
  else:ax.text(67,34,'29 точек опыта 4 в области L',ha='center',size=10.4,color=teal,weight='bold')
 axs[1].set_xlabel('Содержание Cu, ат.%',size=11)
 handles=[Line2D([],[],c=teal,ls='--',label='1565 К'),Line2D([],[],c='#a9412f',lw=2.7,label='1568 К вверху, 1566 К внизу')]+[Line2D([],[],marker=m,color=c,ls='',label=t,ms=6)for t,m,c in [('Опыты 1 и 4','o',navy),('Опыт 2','s','#7740a0'),('Опыт 3','D','#ae481f')]]
 fig.legend(handles=handles,ncol=len(handles),loc='lower center',frameon=False,bbox_to_anchor=(.5,.009),fontsize=10,handlelength=2,columnspacing=1.55)
 output(fig,'cuts')
def hplot(data):
 fig,axs=plt.subplots(1,2,figsize=(11.7,5.38),sharey=True)
 fig.subplots_adjust(left=.09,right=.975,top=.746,bottom=.228,wspace=.09)
 fig.text(.028,.909,'Энтальпия смешения однородной жидкости',size=18.7,weight='bold')
 fig.text(.029,.841,'Точки показывают эксперимент. Линии соответствуют модели A и данным приложения А на тех же составах.',size=10.7,color=muted)
 for i,(ax,q) in enumerate(zip(axs,[.64,.36])):
  sub=sorted([r for r in data if r['q']==q],key=lambda r:r['xCu'])
  ax.set_title('q = '+fl(q,2)+('    /    1568 К    /    90 точек' if not i else '    /    1566 К    /    29 точек'),size=11.5,weight='bold',pad=9)
  ax.grid(c='#d4dfe2',lw=.58);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
  if not i:ax.axvspan(3.705,79.612,fc='#f4d29c',alpha=.36,zorder=-2)
  for f,c,ls in [('H_calc_A',teal,'-'),('H_Miedema_app',orange,'--'),('H_GRACE_app',violet,'-.')]:
   ax.plot([100*r['xCu']for r in sub],[r[f]for r in sub],color=c,ls=ls,lw=1.65)
  ax.scatter([100*r['xCu']for r in sub],[r['Hexp']for r in sub],s=24,color=navy,edgecolor='white',lw=.55,zorder=4)
  ax.set_ylim(-52,3);ax.set_xlim((0,100) if not i else (50,100));ax.set_xlabel('Cu, ат.%',size=10.4)
 axs[0].set_ylabel('ΔH, кДж/моль атомов',size=10.4)
 handles=[Line2D([],[],marker='o',ls='',c=navy,label='Опыт')]+[Line2D([],[],lw=2,c=c,ls=ls,label=t) for c,ls,t in [(teal,'-','CALPHAD A'),(orange,'--','Миедема'),(violet,'-.','GRACE')]]+[Patch(fc='#f8e6c8',label='Есть кристаллы в расчёте A')]
 fig.legend(handles=handles,frameon=False,ncol=5,loc='lower center',bbox_to_anchor=(.5,.016),fontsize=10,columnspacing=1.55)
 output(fig,'enthalpy')
if __name__=='__main__':
 data=builddata();valplot();cutsplot(data);hplot(data)
