"""Public repository identifiers only. No local articles, compositions or search files are sent."""
from papers import *
import time,urllib.parse
def target():
    q=rows('queue_in.csv')
    return {int(r['№']):r for r in q if r['Ветка']=='Dmax'and re.search('Ce|Er|Gd|Sm|Y|Tb|Ho|Nd|Pr|Lu|Tm|La|Yb|Sc',r['Система'])}
def urls(kind,i):
    doi=target()[i]['DOI']
    assert re.fullmatch('10\\.[0-9]{4,5}/[A-Za-z0-9./()_-]+',doi)
    return {'s2':'https://api.semanticscholar.org/graph/v1/paper/DOI:'+doi+'?fields=title,openAccessPdf,url',
            'oaire':'https://api.openaire.eu/search/publications?doi='+urllib.parse.quote(doi,safe='/')+'&format=json',
            'dc':'https://api.datacite.org/dois?query='+urllib.parse.quote('relatedIdentifiers.relatedIdentifier:"'+doi+'"')+'&page[size]=5'}[kind]
def lookup(kind):
    bad=0
    for i in target():
        name=f'{kind}_{i}.json'
        get((name,urls(kind,i)))
        err=obj(name+'.meta.json').get('error','')
        if err:bad+=1
        if bad>=3 or re.search('429|403',err):break
        time.sleep(1.3)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3)as pool:
        list(pool.map(lookup,['s2','oaire','dc']))
