"""Draw the retrospective comparison after replay.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

out = Path(__file__).resolve().parent
data = pd.read_csv(out/"summary.csv")
labels = ["H","H15","HE","HE15","W","W10","C0peaks"]
order = np.arange(len(labels))[::-1]
ink, quiet, guide = "#123147", "#445D70", "#DFE6EB"
colors = ["#9B4A2A", "#006F70"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":ink,
                     "axes.labelcolor":ink,"xtick.color":quiet,"ytick.color":ink,"svg.fonttype":"none"})
fig, axes = plt.subplots(1,3,figsize=(14.2,7.3))
fig.subplots_adjust(left=.115,right=.98,top=.745,bottom=.19,wspace=.15)
fig.text(.025,.936,"Как длина экспериментального ряда меняет оценку моделей",
         size=21,weight="bold")
fig.text(.026,.889,"Историческая выборка   •   Сначала равные веса рядов внутри системы, затем равные веса систем",
         color=quiet,size=12)
fig.legend(handles=[Line2D([],[],linestyle="",marker=m,markersize=8,markeredgewidth=0,
                           color=c,label=t) for m,c,t in zip(("o","s"), colors,
                           ["Все 14 рядов, 7 систем","8 рядов с ≥ 5 составами и ≥ 3 парами, 6 систем"])],
           loc="upper left",bbox_to_anchor=(.015,.869),ncols=2,frameon=False,handletextpad=.3)
# Rows are offset for legibility even when the two measurements coincide.
for j,(ax,field,title,ticks,high) in enumerate(zip(axes,("C","d","hit2"),
        ("Верные пары, %   ↑","Расстояние d, ат.%   ↓","Лидер среди двух, %   ↑"),
        ([45,55,65,75],[0,5,10,15,20],[0,20,40,60,80]),(85,26,90))):
    ax.set_axisbelow(True)
    ax.grid(axis="x",color=guide,linewidth=.9)
    for y in np.arange(.5,len(labels)-.5):
        ax.axhline(y,lw=.75,color=guide,zorder=-1)
    ax.set_ylim(-.54,len(labels)-.46)
    ax.set_xlim(ticks[0]-1,high)
    ax.set_xticks(ticks)
    ax.set_yticks(order,[("H15*" if t=="H15" else t) for t in labels] if not j else [])
    ax.tick_params(axis="both",length=0,pad=8)
    ax.spines[:].set_visible(False)
    ax.set_title(title,loc="left",fontsize=13,color=ink,weight="bold",pad=12)
    for i,scope in enumerate(("all","n5")):
        frame = data[data.subset==scope].set_index("method").loc[labels]
        v = frame[field].to_numpy()*(1 if field=="d" else 100)
        y = order+.178*(1-2*i)
        ax.scatter(v,y,color=colors[i],s=40,marker=("o","s")[i],zorder=4)
        for x,yy in zip(v,y):
            text = (f"{x:.2f}" if field=="d" else f"{x:.1f}").replace(".",",")
            ax.annotate(text,(x,yy),xytext=(7,0),textcoords="offset points",
                        va="center",color=colors[i],size=10)
fig.text(.026,.085,"* H15 — исследовательская поправка к H при доле превращения 15%.  HE15 использует другой исходный центр.",
         color=quiet,size=11)
fig.text(.026,.048,"Случайный выбор двух составов включает лидера в 47,4% и 21,6% случаев соответственно. Стрелки указывают направление улучшения.",
         color=quiet,size=10.5)
for ext in ("png","svg"):
    fig.savefig(out/("historical_comparison."+ext),dpi=150)
