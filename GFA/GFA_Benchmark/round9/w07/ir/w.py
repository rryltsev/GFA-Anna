"""Ir-Ni-Ta and recent W-Ni-Nb leads. Public metadata and accompanying figures."""
from round9.w07.ir.collect import net,D,get,ThreadPoolExecutor,json,time
from round9.w07.eutectic.index import rd
from pathlib import Path
import sys
doi=['10.1016/j.mtla.2026.102685','10.1063/5.0261826','10.1016/j.corsci.2022.110420',
     '10.1016/j.corsci.2022.110227','10.1007/s40843-021-1760-8','10.1016/j.matdes.2025.115138','10.1016/j.corsci.2024.112153']
def pages():
    net.D=D
    for k in ['CN116926447B','CN116926447A']:
        if net.patent(k):
            net.pdf(k)
            break
def meta():
    for i,v in enumerate(doi):
        get(f'm{i}.json','https://api.crossref.org/works/'+v)
def figures(pair):
    i,n=pair
    id=json.loads((D/f'm{i}.json').read_bytes())['message']['alternative-id'][0]
    for k in range(1,n+1):
        get(f'm{i}gr{k}.jpg',f'https://ars.els-cdn.com/content/image/1-s2.0-{id}-gr{k}.jpg')
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        if '--figures'in sys.argv:
            for a in pool.map(figures,[(0,8),(2,2),(3,2),(6,2)]):pass
        else:
            for p in [pool.submit(f)for f in (meta,pages)]:p.result()
