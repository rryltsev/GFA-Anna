from round9.w06.nbni.public import F,get,re,json
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urljoin
def resolve(k,u):
    fp=get(k+'.html',u)
    if not fp:return
    html=fp.read_text(encoding='utf8',errors='replace')
    links=list(dict.fromkeys(urljoin(u,f)for f in re.findall(r'(?:href|content)="([^"]+\.pdf)"',html,re.I)))
    for i,link in enumerate(links[:2]):
        if not re.match(r'https://(?:[\w-]+\.)?(?:desy.de|sulb.uni-saarland.de)/',link):continue
        get(k+str(i)+'.pdf',link)
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        v=[pool.submit(resolve,'desy','https://bib-pubdb1.desy.de/record/396881'),pool.submit(resolve,'sulb','https://doi.org/10.22028/d291-39673'),pool.submit(get,'repo.json','https://api.datacite.org/dois/10.22028/d291-39673')]
        for t in v:t.result()
