from round9.w06.minor.fetch import *
from concurrent.futures import ThreadPoolExecutor
import csv
records=list(csv.DictReader((D/'screen.csv').open(encoding='utf-8-sig')))
entries=[9,14,30,34,48,50,54,85,108,126,131,147,174,191,206,237,275,280,292,295,303,307,312,321,348,351,358,370]
def detail(n):
    doi=records[n]['doi']
    if not doi:return
    get(f'item{n}.json','https://api.crossref.org/works/'+quote(doi,safe='/:'))
    time.sleep(1.1)
def assets():
    jobs=[
        ('Tm.pdf','https://non-crystalline.nimte.ac.cn/uploadfiles/site61/202305/20230516112604-8785449371.pdf'),
        ('Nd.pdf','https://www.jstage.jst.go.jp/article/matertrans/42/4/42_4_670/_pdf'),
        ('Nd.html','https://www.jstage.jst.go.jp/article/matertrans/42/4/42_4_670/_article'),
        ('Tb.pdf','https://mdpi-res.com/d_attachment/metals/metals-12-01399/article_deploy/metals-12-01399.pdf'),
        ('Tb.html','https://www.mdpi.com/2075-4701/12/9/1399')]
    for n,u in jobs:get(n,u)
def missing():
    # Split page 12/25 to isolate any single inaccessible record.
    for ix in range(56,61):
        def query(ix,n):
            return get(f'missing2_{n}_{ix}.json','https://api.openaire.eu/search/publications?'+urlencode({'title':'"bulk amorphous alloys"','format':'json','size':n,'page':ix}),timeout=20)
        if not query(ix,5):
            for j in range(ix*5-4,ix*5+1):query(j,1);time.sleep(1.3)
        time.sleep(1.2)
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        jobs=[pool.submit(assets),pool.submit(missing),pool.submit(lambda:[detail(i)for i in entries])]
        for j in jobs:j.result()
