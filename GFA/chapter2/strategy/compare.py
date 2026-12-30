"""One or two recommendations using the reported points and their original ranks."""
from pilot import *
def run():
    v=[]
    for base in ['Gallego','Toop']:
        for s,i,g,d in observations():
            old=read('candidates').query('system==@s').sort_values('P')
            if s.startswith('Zr'):old=old[old['map']==base]
            assert len(old)==6
            for typ,x in [('rank2',pp(old)[[1]]),('rank12',pp(old)[:2])]:
                v.append(dict(series=i,system=s,version=base,rule=typ,**metric(x,g,d)))
    write('printed',v)
    q=pd.DataFrame(v)
    z=q.groupby(['version','rule','system'])[['distance','C']].mean().groupby(['version','rule']).mean()
    z['hits5']=q.groupby(['version','rule']).hit5.sum()
    print(z);write('printed_summary',z.reset_index())
if __name__=='__main__':run()
