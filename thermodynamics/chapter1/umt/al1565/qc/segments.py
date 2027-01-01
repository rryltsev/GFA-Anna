"""Compare the same 5 ps segments in local order, concentration, mobility and enthalpy."""
from verify_structure import *
from phase_check import msd
R=D/'review'
if __name__=='__main__':
    thermal=table(R/'thermal/segments_5ps.csv')
    segments=[]
    for rec in table(OUT/'summary.csv'):
        sid=rec['id'];rep=rec['replica']
        data=read(OUT/f"{sid}_r{rep}.json")
        path=SRC/sid/('r'+rep)/'frames.npz'
        assert sha(path)==data['cache']['hashes']['frames.npz']
        with np.load(path,allow_pickle=False) as ar:
            f,c,z=ar['frac'],ar['cell'],ar['Z']
        for i in range(0,30,5):
            seg,=[s for s in thermal if s['id']==sid and s['replica']==rep and int(s['start_ps'])==i]
            steps=[x for x in data['order'] if (i+50)*1000<x['step']<=(i+55)*1000]
            a=slice((50+i)*10,(55+i)*10+1)
            power={k:np.mean([x[k]for x in steps]) for k in steps[0] if k.startswith('power_')}
            segments.append(dict(**seg,time_ps=i+50,mean_q6=np.mean([x['mean_q6']for x in steps]),
                max_cluster=max(x['largest_coherent_cluster']for x in steps),
                max_ordered=round(800*max(x['coherent_fraction']for x in steps)),
                mean_ordered=800*np.mean([x['coherent_fraction']for x in steps]),
                peak_mode=max(power,key=power.get,default=''),max_mean_power=max(power.values(),default=0),
                msd1_A2=msd(f[a],c[a],z,10)['all_A2'],msd2_A2=msd(f[a],c[a],z,20)['all_A2']))
    save(OUT/'segments_5ps.csv',segments)
    print('5 ps segments',len(segments))
