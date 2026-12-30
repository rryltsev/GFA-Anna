"""Only Crossref deposits and openly accessible illustrations."""
from round9.w09.method.net import *
seed=['10.1016/j.intermet.2014.09.003','10.1016/j.actamat.2006.02.044','10.1016/j.jnoncrysol.2010.08.003','10.1007/s12666-025-03614-x','10.1016/j.jnoncrysol.2011.06.024','10.1073/pnas.1407780111']
def one(i):
    doi=seed[i]
    p=get('ref'+str(i)+'.json','https://api.crossref.org/works/'+doi)
    if not p:return
    m=json.loads(p.read_bytes())['message'];assert m['DOI'].lower()==doi
    if not doi.startswith('10.1016'):return
    pii=m['alternative-id'][0]
    assert pii.isalnum()and pii.startswith('S')
    for j in range(1,6 if i==0 else 4):
        get(f'r{i}_g{j}.jpg',f'https://ars.els-cdn.com/content/image/1-s2.0-{pii}-gr{j}.jpg')
if __name__=='__main__':
    with ThreadPoolExecutor(2)as pool:list(pool.map(one,range(len(seed))))
