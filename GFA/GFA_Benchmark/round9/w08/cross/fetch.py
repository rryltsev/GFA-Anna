"""Follow selected non-repeated patent numbers and candidate literature. Public metadata only."""
from round9.w07.eutectic import collect as net
from round9.w07.eutectic.index import rd,infos,load,digest,related,prop,text
from pathlib import Path as P
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor
import json,re,sys,time
D=P('round9/w08/cross')
def get(n,u):
    net.D=D
    return net.get(n,u)
def patents():
    net.D=D
    rows=rd('links')
    keys=[338,3006,1235,5061,5420,6100,2610,2637,2639,5212,5548,393,123,1573,1460]
    ids=[]
    for k in keys:
        r=rows[k]
        assert r['cached_or_related']=='0'
        ids.append(r['publication'])
    return ids
def patent(n):
    net.D=D
    return net.patent(n)
def bibliog():
    seeds=['platinum silver phosphorus metallic glass bulk','Pt Ag P metallic glass','Pt Ag phosphorus metallic glass Schroers Johnson Demetriou','lanthanum aluminum carbon bulk metallic glasses ternary rare-earth','precious metal phosphide metallic glasses bulk platinum glass forming']
    for i,q in enumerate(seeds):
        get(f't{i}.json','https://api.crossref.org/works?query.bibliographic='+quote(q)+'&rows=120&select=DOI,title,alternative-id,author,published')
    ref='10.1016/j.intermet.2014.03.020'
    for k,u in [('meta','https://api.crossref.org/works/'+ref),('ss','https://api.semanticscholar.org/graph/v1/paper/DOI:'+ref+'?fields=title,authors,openAccessPdf,citations.title,citations.externalIds,citations.year,references.title,references.externalIds,references.year'),('oc','https://api.opencitations.net/index/v2/citations/doi:'+ref),('oa','https://api.openalex.org/works/https://doi.org/'+ref)]:
        get(k+'.json',u)
if __name__=='__main__':
    net.D=D
    with ThreadPoolExecutor(3)as pool:
        if '--pdf'in sys.argv:
            list(pool.map(net.pdf,sys.argv[2:]))
        elif '--patent'in sys.argv:
            list(pool.map(patent,sys.argv[2:]))
        else:
            task=pool.submit(bibliog)
            list(pool.map(patent,patents()))
            task.result()
