"""Matched metrics per chemistry, two axes share the same 0 reference."""
from .audit import *
titles=[
 ('all','Все исходные наблюдения'),
 ('no_patent','Без патента Yb'),
 ('xrd','Без спорной строки XRD'),
 ('published','Без двух расхождений Ce и Ho'),
 ('ten','Без трёх значений 10 мм у Ce'),
 ('boride','Без трёх составов B–Co–W'),
 ('rounding','Без трёх сумм 100,1 ат.%'),
 ('ho_range','Без двух составов с 50% Ho'),
 ('ho_all','Без шести составов с Ho < 55%'),
 ('union','Все оговорки, Ho = 50%'),
 ('union_no_patent','То же, без патента Yb'),
 ('combined','Все оговорки, Ho < 55%'),
 ('combined_no_patent','То же, без патента Yb')]
def num(x,n=4):return ('%.*f'%(n,float(x))).replace('.',',')
def data(rec=False):
 a={(x['case'],x['method']):x for x in rows(D/'stress.csv')}
 b={(x['case'],x['metric']):x for x in rows(D/'stress_delta.csv')}
 o=[];ms=['W','negP','H','RF'];score=['C','hit2']
 for case,title in titles:
    u=a[case,'W'];out=[case,title,u['systems'],u['sources'],u['n'],u['pairs']]
    for met in score:
        vals=[F(a[case,m][met])for m in ms];delta=F(b[case,met]['W_minus_negP'])
        assert abs(vals[0]-vals[1]-delta)<F('1e-12')
        out.extend([num(v)for v in [*vals,delta]])
    o.append(out)
 save('Варианты.csv',['Код','Исключения','Систем','Источников','Составов','Пар']+[f'{k} {m}'for k in ('C','Hit@2')for m in ('W','−P','H','RF','Δ(W−(−P))')],o,rec,';')
 return o,b
def main():
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 import matplotlib.ticker as tick
 out,b=data();blue='#0B6065';red='#B75030';ink='#172E42';muted='#425B6A'
 plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.edgecolor':'none','xtick.color':muted})
 fig=plt.figure(figsize=(13,7.6),facecolor='white')
 fig.text(.035,.933,'Как меняется разница между W и −P при исключении спорных данных',weight='bold',fontsize=17.6)
 fig.text(.035,.889,'У каждой тройки одинаковый вес. Отрицательная разница означает преимущество −P, положительная — W.',fontsize=11.3,color=muted)
 cols=[(.036,'Какие данные исключены'),(.365,'Систем'),(.425,'Составов'),(.49,'Пар')]
 for x,name in cols:fig.text(x,.810,name,size=10.2,weight='bold',ha='left' if x<.3 else 'center')
 y0=.137;height=.645
 for i,row in enumerate(out):
    y=y0+height*(12.5-i)/13
    if i in (0,9,11):fig.add_artist(plt.Rectangle((.027,y-height/26),.944,height/13,facecolor='#EAF3F5',edgecolor='none',transform=fig.transFigure,zorder=-5))
    for j,col in enumerate([1,2,4,5]):
        fig.text(cols[j][0],y,row[col],fontsize=10.25,ha='left'if j==0 else'center',va='center',weight='bold'if i in (0,9,11)else'normal')
 for x,k,h in [(.534,'C','ΔC  ·  порядок пар'),(.762,'hit2','ΔHit@2  ·  лучший состав')]:
    ax=fig.add_axes((x,y0,.205,height),facecolor='none')
    ax.set_title(h,pad=15,fontsize=11.2,weight='bold',color=ink)
    ax.set_xlim(-.21,.15);ax.set_ylim(12.5,-.5);ax.set_yticks([])
    ax.set_xticks([-.15,-.1,-.05,0,.05,.1])
    ax.xaxis.set_major_formatter(tick.FuncFormatter(lambda a,i:num(a,2) if a else'0'))
    ax.tick_params(length=0,labelsize=8.5,pad=5);ax.grid(axis='x',color='#CBD8DB',linewidth=.5);ax.set_axisbelow(True)
    ax.axvline(0,color=ink,lw=1.05)
    for i,(code,lab)in enumerate(titles):
        v=float(b[code,k]['W_minus_negP']);v=0 if abs(v)<1e-9 else v
        color=red if v<0 else(blue if v>0 else ink)
        ax.plot([0,v],[i,i],color=color,lw=2.3)
        ax.scatter([v],[i],s=33,c=color,zorder=3)
        ax.annotate(num(v,3),(v,i),xytext=(-6 if v<0 else 6,0),textcoords='offset points',fontsize=9.3,color=color,ha='right'if v<0 else'left',va='center')
 fig.text(.035,.049,'Во всех объединённых вариантах у Ce остаются четыре числа, поэтому тройка исключается целиком. Оценка ретроспективная.',size=10.4,color=muted)
 out=D/'sensitivity.png';assert not out.exists()
 fig.savefig(out,dpi=160);plt.close(fig)
if __name__=='__main__':
 if '--record'in sys.argv:data(True);main()
 else:data()
