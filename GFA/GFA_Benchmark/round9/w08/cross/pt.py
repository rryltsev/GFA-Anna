"""Retrieve EPFL dissertation and related open texts."""
from round9.w08.cross.material import *
ep='5dde94fb-9c22-4a43-ba9c-cc8a6d6dd5ef'
def thesis():
    for s in ['https://fileserver-az.core.ac.uk/download/pdf/148028376.pdf','https://core.ac.uk/download/pdf/148028376.pdf']:
        if get('T7517.pdf',s):break
    get('T7517.html','https://infoscience.epfl.ch/entities/publication/'+ep)
    get('Tbundles.json','https://infoscience.epfl.ch/server/api/core/items/'+ep+'/bundles')
    get('T7517.json','https://api.datacite.org/dois/10.5075/epfl-thesis-7517')
def review():
    for u in [load(D/'oa0.json')['best_oa_location']['pdf_url'],'https://pdfs.semanticscholar.org/e37d/90c89558073c0134bb7c790b37343b1fee1e.pdf']:
        if get('Houghton.pdf',u):break
    for i in [4,5]:
        u=[k['pdf_url']for k in load(D/f'oa{i}.json')['locations']if k['pdf_url']][-1]
        get(f'r{i}.pdf',u)
    get('melt.html','https://patents.justia.com/patent/20150159240')
    get('de.html','https://patents.google.com/patent/WO2024046742A1/de')
def cites():
    for i,q in enumerate(['Pt-B-Si ternary alloys glass formation platinum glasses','Development of a new family of phosphorous-free Pt-based bulk metallic glasses','Pt Si B metallic glass forming platinum glass boron silicon','amorphous glass alloy platinum silicon solder platinum alloys critical casting']):
        get(f'si{i}.json','https://api.crossref.org/works?query.bibliographic='+quote(q)+'&rows=100&select=DOI,title,alternative-id,author,published')
if __name__=='__main__':
    with ThreadPoolExecutor(3)as pool:
        for t in [pool.submit(fn)for fn in [thesis,review,cites]]:t.result()
