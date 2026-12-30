"""Additional primary checks for independently normalized sulfur additives."""
from round9.w06.minor import fetch as net
from concurrent.futures import ThreadPoolExecutor
import json,re,time
F=net.P('round9/w06/nbni')
def get(n,u):
    net.D=F
    return net.get(n,u,timeout=15)
def figures():
    a=get('Kuball.json','https://api.crossref.org/works/10.1016/j.scriptamat.2017.11.011')
    if not a:return
    code=json.loads(a.read_bytes())['message']['alternative-id'][0]
    for i in [1,2,3,4,5]:
        f=f'gr{i}.jpg';time.sleep(.65)
        if not get(f,'https://ars.els-cdn.com/content/image/1-s2.0-'+code+'-'+f):break
def patent():
    a=get('wo.html','https://patents.google.com/patent/WO2019038415A1/de')
    if not a:return
    code=re.findall(r'https://patentimages.storage.googleapis.com/[-a-zA-Z0-9/]+/WO2019038415A1\.pdf',a.read_text(encoding='utf8'))
    if code:get('wo.pdf',code[0])
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        api=[pool.submit(figures),pool.submit(patent),pool.submit(get,'KuballOA.json','https://api.openalex.org/works/https://doi.org/10.1016/j.scriptamat.2017.11.011')]
        for t in api:t.result()
