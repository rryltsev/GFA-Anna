"""Смещение центра вдоль химической оси. Соседи заданы в едином образе PBC."""
import numpy as np

def offset(center,neighbors,types,x,min_axis_ratio=0.15):
    """Длина проекции в единицах координат, относительное смещение и качество.
    Ось от центроида группы X к центроиду Zr. Вектора и центроиды в лабораторной системе.
    """
    r=np.asarray(neighbors,float)
    c=np.asarray(center,float)
    s=np.asarray(types)
    if (r.ndim!=2 or r.shape[1]!=3 or r.shape[0]<3 or c.shape!=(3,) or
        not np.isfinite(r).all() or not np.isfinite(c).all() or s.shape!=(len(r),)
        or x not in ('Ni','Cu') or not np.isin(s,['Zr',x,'Al']).all()
        or not (np.isfinite(min_axis_ratio) and min_axis_ratio>=0)):
        raise ValueError('check center, neighbors, types, x, min_axis_ratio')
    mean=r.mean(axis=0)
    radius=float(np.sqrt(np.mean(np.sum((r-mean)**2,axis=1))))
    out={'valid':False,'reason':'missing_group','projection':np.nan,
         'relative':np.nan,'axis':np.full(3,np.nan),'axis_ratio':np.nan,'radius':radius}
    if not (np.any(s=='Zr') and np.any(s==x)):return out
    if radius<=0:raise ValueError('collapsed shell')
    a=r[s=='Zr'].mean(axis=0)-r[s==x].mean(axis=0)
    d=float(np.linalg.norm(a));out['axis_ratio']=d/radius
    if d/radius < max(1e-10,min_axis_ratio):
        out['reason']='small_axis';return out
    axis=a/d
    u=float((c-mean)@axis)
    out.update(valid=True,reason='ok',projection=u,relative=u/radius,axis=axis)
    return out
