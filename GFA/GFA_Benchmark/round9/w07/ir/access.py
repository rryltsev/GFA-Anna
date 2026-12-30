from round9.w07.ir.collect import net,D,doi,root,get,ThreadPoolExecutor,json,time
links=[
 ('x21m.pdf',root.replace('https://static-content.springer-cdn.net/','https://media.springernature.com/full/springer-static/')+'1_ESM.pdf'),
 ('x21l.pdf',root.replace('https://static-content.springer-cdn.net/','https://link.springer.com/content/pdf/')+'1_ESM.pdf'),
 ('x21n.html','https://www.nature.com/articles/s41563-021-01129-6#Sec8'),
 ('ir3.json','https://api.crossref.org/works?query.title=Ir-Ni-Ta+bulk+metallic+glasses&rows=100&select=DOI,title,alternative-id'),
 ('ira.json','https://api.crossref.org/works?query.title=Ir-Co-Ta+bulk+metallic+glasses&rows=100&select=DOI,title,alternative-id'),
 ('iry.json','https://api.crossref.org/works?query.title=Ni-Ta-Ir+bulk+metallic+glasses&rows=100&select=DOI,title,alternative-id'),
 ('ire.json','https://api.openalex.org/works?search=%22Ir10Ni55Ta35%22&select=id,doi,title,open_access&per_page=50'),
 ('irh.json','https://api.openalex.org/works?search=%22Ir20Co40Ta40%22&select=id,doi,title,open_access&per_page=50'),
 ('irni.json','https://api.openalex.org/works?search=%22Ir-Ni-Ta%22+AND+%22metallic+glass%22&select=id,doi,title,open_access&per_page=100')]
def more():
    for n,u in links[3:]:
        get(n,u);time.sleep(1.8)
def sup():
    for n,u in links[:3]:
        a=get(n,u)
        if a and n.endswith('.pdf'):break
if __name__=='__main__':
    with ThreadPoolExecutor(2)as pool:
        v=[pool.submit(t)for t in [more,sup]]
        for a in v:a.result()
