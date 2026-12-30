"""Check open academic and journal data including the publisher's supporting file."""
from round9.w07.eutectic import collect as net
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path as P
from urllib.parse import quote
import re,json,sys,time
D=P('round9/w07/ir')
doi='10.1038/s41563-021-01129-6'
def get(n,u):
    net.D=D
    return net.get(n,u)
root='https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41563-021-01129-6/MediaObjects/41563_2021_1129_MOESM'
def urls():
    urls={
      'xy21.pdf':'https://iop.cas.cn/xwzx/kydt/202111/P020211110561631120576.pdf',
      'springer.html':'https://www.nature.com/articles/s41563-021-01129-6',
      'xy21.json':'https://api.crossref.org/works/'+doi,
      'xy21OA.json':'https://api.openalex.org/works/https://doi.org/'+doi,
      'xy21OC.json':'https://api.opencitations.net/index/v2/citations/doi:'+doi,
      'xy21ss.json':'https://api.semanticscholar.org/graph/v1/paper/DOI:'+doi+'?fields=title,authors,openAccessPdf,citations.title,citations.externalIds,citations.year',
      'xy21si.pdf':root+'1_ESM.pdf',
      'xy21data.json':'https://api.datacite.org/dois?query="'+doi+'"',
      'xy21fig.json':'https://api.figshare.com/v2/articles?resource_doi='+doi,
      'ir2.json':'https://api.crossref.org/works?query.title=iridium+based+metallic+glasses&rows=100&select=DOI,title,alternative-id',
      'ir3.json':'https://api.crossref.org/works?query.title=Ir-Ni-Ta+bulk+metallic+glasses&rows=100&select=DOI,title,alternative-id',
      'ir4.json':'https://api.crossref.org/works?query.title=high+temperature+combinatorial+metallic+glass+Ta+Ir+Ni&rows=100&select=DOI,title,alternative-id'}
    with ThreadPoolExecutor(3)as pool:
        a=[pool.submit(get,n,u)for n,u in urls.items()]
        for i in a:i.result()
    if not (D/'xy21.pdf').exists():get('x21.pdf','https://www.sslab.org.cn/uploads/%E7%A7%91%E7%A0%94%E8%BF%9B%E5%B1%95/20211112/P020211110561631120576.pdf')
    if not (D/'xy21si.pdf').exists():get('x21si.pdf',root.replace('art%3A','art:')+'1_ESM.pdf')
if __name__=='__main__':urls()
