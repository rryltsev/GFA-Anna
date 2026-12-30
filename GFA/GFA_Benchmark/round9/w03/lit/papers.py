"""Batch download of publicly available figures and bibliographic sources. No external calculations."""
from round9.catalog import fetch as net
from pathlib import Path
from urllib.parse import urlencode,quote
import json,sys
D=Path(__file__).resolve().parent
net.folder=D
doi={47:'10.1063/1.2183367',48:'10.1016/j.jallcom.2006.09.064'}
def primary():
    u='https://ars.els-cdn.com/content/image/1-s2.0-S0925838806014721-gr'
    q=[(f'chen{n}.'+ft,u+str(n)+'.'+ft) for n in (1,2,6) for ft in ('gif','sml')]
    for no,s in doi.items():
        q+=[(f'oa{no}.json','https://api.openalex.org/works/https://doi.org/'+s),
            (f's2_{no}.json','https://api.semanticscholar.org/graph/v1/paper/DOI:'+s+'?fields=title,authors,year,openAccessPdf,externalIds,citations.title,citations.year,citations.externalIds,citations.openAccessPdf'),
            (f'oc{no}.json','https://api.opencitations.net/index/v2/citations/doi:'+s)]
    net.parallel(q)
def papers():
    q=[]
    for no in doi:
        w=D/f'oa{no}.json'
        if not w.exists():continue
        a=json.loads(w.read_bytes())
        print(a['title'],a['open_access'],[(z['display_name'],z['id'])for z in [x['author']for x in a['authorships']]],a['cited_by_count'])
        for label,kind in [('cites','cites:'+a['id'].split('/')[-1]),('author','author.id:'+a['authorships'][0]['author']['id'].split('/')[-1])]:
            for page in range(1,3 if kind.startswith('author') else 2):
                par={'filter':kind,'per_page':200,'page':page,'select':'id,title,doi,publication_year,open_access,authorships,locations'}
                q+=[(f'{label}{no}_{page}.json','https://api.openalex.org/works?'+urlencode(par))]
    net.parallel(q)
if __name__=='__main__':{'a':primary,'b':papers}[sys.argv[1]]()
