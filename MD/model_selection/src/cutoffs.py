import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
a=dict(np.load('reference/nomad/cu46zr46al8_all.npz'))
z=a['z']
r=np.arange(0,6.01,.02)
i,j=np.triu_indices(len(z),1)
b=a['xyz'][:,i]-a['xyz'][:,j]
ds=b@np.linalg.inv(a['cell'])
d=np.linalg.norm((ds-np.rint(ds))@a['cell'],axis=-1)
vol=np.linalg.det(a['cell'])
assert np.min(1/np.linalg.norm(np.linalg.inv(a['cell']),axis=1))>12
for k in [8,12]:
    radii=np.zeros((41,41))
    table={'r_A':r[:-1]+.01}
    for p,q in [(40,40),(40,29),(40,13),(29,29),(29,13),(13,13)]:
        mask=((z[i]==p)&(z[j]==q))|((z[j]==p)&(z[i]==q))
        s=np.histogram(d[:,mask].ravel(),r)[0]/(np.diff(r**3)*4*np.pi/3*mask.sum()*sum(1/vol))
        g=gaussian_filter1d(s,k/2)
        peak=find_peaks(g,prominence=g.max()*.05)[0][0]
        mins=find_peaks(-g,prominence=g.max()*.022)[0]
        boundary=r[mins[mins>peak][0]]+.01
        radii[p,q]=radii[q,p]=boundary
        table[str(p)+'_'+str(q)]=g
        print(k,p,q,round(boundary,2))
    np.save(f'configs/pair{k}.npy',radii)
    pd.DataFrame(table).to_csv(f'results/pair{k}.csv',index=False)
