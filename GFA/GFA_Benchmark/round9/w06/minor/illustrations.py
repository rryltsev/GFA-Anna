from round9.w06.minor.fetch import *
from concurrent.futures import ThreadPoolExecutor
def figure(n,ix):
    meta=json.loads((D/f'item{n}.json').read_bytes())['message']
    code=meta['alternative-id'][0]
    tag='gr'+str(ix)
    for ext in ('.jpg','_lrg.jpg','.gif'):
        p=get(f'f{n}_{tag}'+ext,'https://ars.els-cdn.com/content/image/1-s2.0-'+code+'-'+tag+ext,timeout=13)
        if p is not None:return
        time.sleep(.7)
def figs(n):
    for i in {295:[1,2],191:[1],126:[1],321:[1],351:[1],370:[1],9:[1]}[n]:
        figure(n,i);time.sleep(.9)
def more():
    get('Nd97.pdf','https://www.jstage.jst.go.jp/article/matertrans1989/38/11/38_11_1027/_pdf')
    get('al358.pdf','https://link.springer.com/content/pdf/10.1007/s11433-010-0142-x.pdf')
    get('mzsn.json','https://api.crossref.org/works/10.1515/zna-1986-1204')
    get('mzsn.pdf','https://www.degruyterbrill.com/document/doi/10.1515/zna-1986-1204/pdf')

if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        jobs=[pool.submit(more)]+[pool.submit(figs,n)for n in (295,191,126,321,351,370,9)]
        for j in jobs:j.result()
