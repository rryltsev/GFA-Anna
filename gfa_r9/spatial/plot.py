"""Draw H for all systems. Uses public inputs only. Optional dependency matplotlib."""
import argparse,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Polygon
from run import HERE,read,xyz,continuous,union

def clip(poly,axis,sign,limit):
    out=[]
    for v,w in zip(poly,poly[1:]+poly[:1]):
        a=sign*(v[axis]-limit)
        b=sign*(w[axis]-limit)
        if a<=0:out.append(v)
        if (a<=0)!=(b<=0):
            out.append(tuple(x+(z-x)*a/(a-b) for x,z in zip(v,w)))
    return out

corners=[(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)]
def shape(cs,r):
    pts=corners
    for c in cs:
        for i in range(3):
            for sign in [-1,1]:
                pts=clip(pts,i,sign,c[i]+sign*r)
    return pts
def area(pts):
    return abs(sum(x[0]*y[1]-x[1]*y[0] for x,y in zip(pts,pts[1:]+pts[:1])))
def xy(p):
    return (p[1]+.5*p[2],p[2]*math.sqrt(3)*.5)
def draw(root):
    dark,teal,red,muted,fill='#112f42','#08766e','#ce541d','#476173','#a1e0d1'
    centers={}
    for r in read(HERE/'inputs/centres.csv'):
        centers.setdefault((r['system'],r['model_id']),[]).append(xyz(r))
    # Independent polygon check of both individual areas, their union and overlap.
    for cs in centers.values():
        for q in [.05,.1,.2,.3,.5,1.]:
            rad=continuous(cs,q)
            a,b,h,z=union(cs,rad)
            assert abs(a-area(shape(cs[:1],rad)))<1e-12
            assert abs(b-area(shape(cs[1:],rad)))<1e-12
            assert abs(h-area(shape(cs,rad)))<1e-12 and abs(z-q)<1e-12
    data=read(root/'results/labels.csv')
    order=['Al-Co-Ho','Ce-Cu-Ga','B-Co-W','Ag-Mg-Yb','Al-C-La','Ca-Mg-Pd','Cu-Mg-Yb','Mg-Pd-Yb','Mg-Yb-Zn']
    assert set(order)==set(r['system'] for r in data)
    fig,axes=plt.subplots(3,3,figsize=(10.9,12.2),facecolor='white')
    fig.subplots_adjust(top=.88,bottom=.062,left=.03,right=.97,wspace=.06,hspace=.21)
    fig.text(.045,.945,'Где находятся измеренные составы относительно области H',color=dark,weight='bold',fontsize=16.8)
    fig.text(.045,.913,'В каждой системе выделено 20 % площади. Под диаграммами указано число попавших в область составов.',color=muted,fontsize=10.4)
    for ax,s in zip(axes.flat,order):
        ax.axis('off')
        ax.set_xlim(-.15,1.15)
        ax.set_ylim(-.17,1.03)
        ax.set_aspect('equal')
        ax.add_patch(Polygon(list(map(xy,corners)),facecolor='#f5f8fa',edgecolor='none'))
        rows=[r for r in data if r['system']==s]
        cs=centers[s,'H']
        radius=continuous(cs,.2)
        for c in cs:
            ax.add_patch(Polygon(list(map(xy,shape([c],radius))),facecolor=fill,edgecolor='none'))
        for i in range(3):
            for k in [.2,.4,.6,.8]:
                ends=[]
                for j in [1,2]:
                    v=[0.,0.,0.]
                    v[i]=k
                    v[(i+j)%3]=1-k
                    ends.append(xy(v))
                ax.plot(*zip(*ends),color='#d5e1e6',lw=.55,zorder=1)
        ax.add_patch(Polygon(list(map(xy,corners)),facecolor='none',edgecolor=muted,lw=.85))
        ax.scatter(*zip(*map(xy,cs)),marker='+',s=56,color=teal,lw=1.6,zorder=3)
        for i,(name,pt) in enumerate(zip(s.split('-'),corners)):
            a,b=xy(pt)
            ax.text(a+[-.055,.055,0][i],b+[.002,.002,.05][i],name,ha='center',va='center',weight='bold',color=dark,fontsize=9)
        counts=[0,0,0]
        for row in rows:
            x=xyz(row)
            active=min(max(abs(i-j) for i,j in zip(x,c)) for c in cs)<=radius
            high=float(row['low'])>=5
            counts[0]+=active
            counts[1]+=high
            counts[2]+=active and high
            ax.scatter(*xy(x),s=29 if high else 13,marker='D' if high else 'o',
                       color=red if high else dark,edgecolor='white',linewidth=.42,zorder=4+high)
        ax.text(.5,-.095,f'{s.replace("-","–")}    {counts[0]} / {len(rows)}',ha='center',color=dark,weight='bold',fontsize=10.2)
        if counts[1]:
            ax.text(.5,-.17,f'От 5 мм    {counts[2]} / {counts[1]}',ha='center',color=red,fontsize=9.5)
    handles=[Patch(facecolor=fill,label='Область H'),Line2D([],[],marker='+',markersize=9,color=teal,ls='',label='Центры H'),
             Line2D([],[],marker='o',color=dark,ls='',label='Менее 5 мм'),Line2D([],[],marker='D',color=red,ls='',label='От 5 мм')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.007),frameon=False,ncol=4,labelcolor=dark,fontsize=10)
    fig.savefig(HERE/'regions.png',dpi=165)
    print('Validated 114 geometric budgets by clipping and polygon area')
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--root',type=Path,default=HERE.parent)
    draw(arg.parse_args().root)
