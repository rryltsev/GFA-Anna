"""Одинаковые гистограммы и разные истории. Никаких физических данных."""
import numpy as np
from events import detect_events
def controls():
    # У каждого центра по шесть интервалов, по 25 кадров в каждом.
    a=np.random.default_rng(25122026).normal(0,0.05,(2,6,25))
    a[0]-=1.;a[1]+=1.
    b=a.copy(); b[:,1::2]=a[::-1,1::2]
    group=np.repeat(np.arange(6),25)
    result={}
    for name,y,seg in [('fixed',a,group*0),('switch',b,group*0),('replaced',b,group)]:
        traces=y.reshape(2,-1)
        np.testing.assert_array_equal(np.sort(traces.ravel()),np.sort(a.ravel()))
        labels=np.where(np.abs(traces)>=.6,np.sign(traces),0).astype(int)
        reasons=['breakup']*int(seg[-1])+['end']
        calls=[detect_events(row,seg,5,reasons) for row in labels]
        result[name]=[sum(call[key] for call in calls)
                      for key in ['n_switch','n_return','n_segments_return']]
    return result
if __name__=='__main__':
    print('Synthetic only: switches, sliding returns, episodes with returns')
    for name,out in controls().items():print(name,*out)
