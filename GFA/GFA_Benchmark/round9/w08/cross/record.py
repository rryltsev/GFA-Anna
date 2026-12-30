"""Check open PDFs and article records for the five-composition lead and Pt references."""
from round9.w08.cross.material import *
from urllib.parse import urlencode
def articles():
    for i in [9,0,5,4,2,1]:
        doi=titles()[i]
        if not (D/f'key{i}.json').exists():get(f'key{i}.json','https://api.crossref.org/works/'+doi)
        get(f'oa{i}.json','https://api.openalex.org/works/https://doi.org/'+doi)
        get(f'oc{i}.json','https://api.opencitations.net/index/v2/citations/doi:'+doi)
def other():
    for i in [9,0,5]:
        doi=titles()[i]
        get(f'se{i}.json','https://api.semanticscholar.org/graph/v1/paper/DOI:'+doi+'?fields=title,abstract,openAccessPdf,citations.title,citations.externalIds,citations.year,references.title,references.externalIds,references.year')
        time.sleep(1)
def files():
    p='S223878542030212X'
    urls=['https://www.elsevier.es/en-revista-journal-materials-research-technology-219-pdf-'+p,'https://www.sciencedirect.com/science/article/pii/'+p+'/pdfft?isDTMRedir=true&download=true','https://api.elsevier.com/content/article/pii/'+p+'?httpAccept=application/pdf']
    for u in urls:
        if get('five.pdf',u):break
    get('five.html','https://www.sciencedirect.com/science/article/pii/'+p)
    get('five.xml','https://api.elsevier.com/content/article/PII:'+p+'?httpAccept=text/xml')
    doi=titles()[9]
    get('five.json','https://doaj.org/api/search/articles/doi:'+quote(doi,safe=''))
    get('fiveOA.json','https://api.openaire.eu/search/publications?doi='+doi+'&format=json')
    get('fiveCore.json','https://api.core.ac.uk/v3/search/works?q=doi:'+quote(doi,safe=''))
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        for t in [pool.submit(fn)for fn in [files,articles,other]]:t.result()
